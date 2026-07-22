#!/usr/bin/env python3
"""
louvre_watch.py — ルーブル美術館 公式チケット枠のウォッチャー

設計思想:
  - 「自動購入」はしない。空きを検知したら大音量で人間を呼ぶだけ。
    決済はあなたの手で行う（これが規約リスク・誤購入リスクの両方を最小化する）
  - ヘッドレスではなく「実ブラウザを表示して」動かす。
    bot検知は headless Chromium の指紋を高確率で見抜くため。
  - user-data-dir を固定してCookieを保持。Cloudflare/DataDome系のチャレンジを
    毎回やり直さずに済む。

前提:
  pip install playwright
  playwright install chromium

使い方:
  python louvre_watch.py
  → ブラウザが開く
  → 【手動で】日付を今日、人数を2名まで選び、時間枠一覧が出る画面まで進む
  → ターミナルに戻って Enter
  → 以降、その画面を定期リロードして監視する
"""

import asyncio
import random
import re
import subprocess
import sys
import time
from datetime import datetime

from playwright.async_api import async_playwright

# ------------------------------------------------------------------
# 設定
# ------------------------------------------------------------------
START_URL = "https://ticket.louvre.fr/en"

# リロード間隔（秒）。ジッターを乗せて機械的な等間隔を避ける。
# 10秒などにすると相手サーバに負荷をかけるうえ、レート制限でBANされ本末転倒。
INTERVAL_MIN = 75
INTERVAL_MAX = 105

# 何名分必要か（本文中の人数表示チェックに使う。表示仕様は未確認なので参考程度）
NEEDED_SEATS = 2

# 「空きがない」ことを示す語（この語が消えたら空いた可能性）
SOLD_OUT_MARKERS = [
    "sold out", "no longer available", "not available",
    "complet", "plus de disponibilit", "indisponible",
    "満席", "完売",
]

# 「空きがある」ことを示す語 / パターン
AVAILABLE_MARKERS = [
    "add to cart", "book", "reserve", "select a time",
    "ajouter au panier", "réserver", "choisir un créneau",
]

# 時間枠らしき文字列（09:30 など）。枠が出現＝在庫復活のシグナルになりうる。
SLOT_PATTERN = re.compile(r"\b(0[89]|1[0-9]|2[0-2]):[0-5][0-9]\b")

USER_DATA_DIR = "./.louvre_profile"
# ------------------------------------------------------------------


def alert(message: str) -> None:
    """OSに応じて可能な限りうるさく通知する。"""
    print("\a" * 5)  # ターミナルベル
    print(f"\n{'=' * 60}\n!!! {message} !!!\n{'=' * 60}\n")
    if sys.platform == "darwin":
        for _ in range(3):
            subprocess.run(["afplay", "/System/Library/Sounds/Sosumi.aiff"], check=False)
        subprocess.run(["say", "-v", "Kyoko", "チケットが出ました。すぐ買ってください。"], check=False)
        subprocess.run([
            "osascript", "-e",
            f'display notification "{message}" with title "LOUVRE" sound name "Sosumi"',
        ], check=False)
    elif sys.platform.startswith("linux"):
        subprocess.run(["notify-send", "-u", "critical", "LOUVRE", message], check=False)


def judge(text: str) -> tuple[bool, str]:
    """ページ本文から空きの有無を推定する。

    サイトのDOM構造は未検証のため、これは決定的な判定ではなく
    「人間を呼ぶかどうか」のトリガーに過ぎない。誤検知は許容する設計。
    （見逃しより誤検知のほうが遥かに安い）
    """
    low = text.lower()
    sold_out = any(m in low for m in SOLD_OUT_MARKERS)
    avail_word = any(m in low for m in AVAILABLE_MARKERS)
    slots = SLOT_PATTERN.findall(text)

    if not sold_out and (avail_word or slots):
        return True, f"売切表示なし / 枠らしき時刻 {len(slots)} 件検出"
    if slots and avail_word:
        return True, f"予約語＋時刻枠 {len(slots)} 件を同時検出"
    return False, "変化なし"


async def main() -> None:
    async with async_playwright() as p:
        ctx = await p.chromium.launch_persistent_context(
            USER_DATA_DIR,
            headless=False,          # 実ブラウザ表示。ここを True にすると検知されやすい
            locale="fr-FR",
            timezone_id="Europe/Paris",
            viewport={"width": 1280, "height": 900},
            args=["--disable-blink-features=AutomationControlled"],
        )
        page = ctx.pages[0] if ctx.pages else await ctx.new_page()
        await page.goto(START_URL, wait_until="domcontentloaded")

        print("\n" + "-" * 60)
        print("ブラウザで【手動】操作してください:")
        print("  1) 言語/日付を選び、本日の日付を指定")
        print(f"  2) 人数を {NEEDED_SEATS} 名に設定")
        print("  3) 時間枠の一覧が表示される画面まで進む")
        print("  4) Cookie同意 / bot チャレンジがあればここで突破しておく")
        print("-" * 60)
        input("準備できたら Enter を押す > ")

        watch_url = page.url
        print(f"監視対象 URL: {watch_url}\n")

        n = 0
        while True:
            n += 1
            stamp = datetime.now().strftime("%H:%M:%S")
            try:
                await page.goto(watch_url, wait_until="networkidle", timeout=45000)
                await page.wait_for_timeout(2500)
                text = await page.inner_text("body")
            except Exception as e:  # noqa: BLE001
                print(f"[{stamp}] #{n} 取得失敗: {type(e).__name__}")
                await asyncio.sleep(30)
                continue

            hit, reason = judge(text)
            print(f"[{stamp}] #{n} {'★HIT★' if hit else '---'} {reason}")

            if hit:
                await page.screenshot(path=f"hit_{int(time.time())}.png", full_page=True)
                alert("ルーブルに空きが出た可能性。ブラウザを確認して購入せよ")
                input("確認したら Enter で監視を再開 > ")

            await asyncio.sleep(random.uniform(INTERVAL_MIN, INTERVAL_MAX))


if __name__ == "__main__":
    try:
        asyncio.run(main())
    except KeyboardInterrupt:
        print("\n監視終了")
