"""Create the standalone README figure from the public hand-task aggregates."""

from html import escape

from . import ROOT
from .__main__ import load


def draw(hand):
    navy, sea, rust = "#102e42", "#006c63", "#9b381a"
    dim = "#465f6a"
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="530" viewBox="0 0 1100 530" role="img" aria-labelledby="title desc">',
        '<title id="title">同じ手の検査点と握力が逆方向に動いた</title>',
        '<desc id="desc">ALSの5人中、手の検査を続けられた2人。4つの手で物を移す検査点は上昇し、握力の値は低下。つまむ力は2つずつに分かれた。</desc>',
        '<rect width="1100" height="530" rx="12" fill="#f6f9fa"/>',
        '<g font-family="Noto Sans CJK JP,Yu Gothic,Meiryo,sans-serif">',
    ]

    def text(x, y, s, size, fill=navy, weight=500):
        parts.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}">{escape(s)}</text>'
        )

    def signed(x):
        return f"{x:+g}".replace("-", "−")

    text(42, 43, "ALS    /    04      手の動きと力", 19, sea, 700)
    text(42, 99, "物を動かす検査と握力を、同じ手で比べた", 36, navy, 750)
    text(
        42,
        143,
        "治療とリハビリを受けた5人のうち、検査を続けられた2人の両手。初回から最終回までの変化。",
        20,
        dim,
    )
    for i, (s, key, unit) in enumerate(
        [
            ("物を移す検査", "stef_change_points", "点"),
            ("握力", "grip_change_kg", "kg"),
            ("つまむ力", "pinch_change_kg", "kg"),
        ]
    ):
        r = hand[key]
        y = 177 + 80 * i
        text(42, y + 41, s, 25, navy, 700)
        lo, hi = r["range"]
        for j in range(hand["hands"]):
            up = j < r["up"]
            color = sea if up else rust
            bg = "#ddf1ed" if up else "#fce7de"
            x = 274 + j * 111
            parts.append(
                f'<rect x="{x}" y="{y}" width="99" height="61" rx="9" fill="{bg}"/>'
            )
            path = "M0 14V-13 M-9 -4L0 -13L9 -4" if up else "M0 -14V13 M-9 4L0 13L9 4"
            parts.append(
                f'<path d="{path}" transform="translate({x + 49.5} {y + 30.5})" stroke="{color}" stroke-width="4" stroke-linecap="round" stroke-linejoin="round" fill="none"/>'
            )
        text(753, y + 40, f"{signed(lo)} 〜 {signed(hi)} {unit}", 25, navy, 650)
    text(
        42,
        456,
        "1マスは片手。変化の方向で並べたため、縦の対応はありません。治療による効果は判定できません。",
        18,
        dim,
    )
    text(
        42,
        497,
        "小倉ら 『神経治療学』 2017年 34巻 43–46頁 ｜ 和文本文と図2の再集計",
        18,
        sea,
        600,
    )
    parts.append("</g></svg>")
    return "\n".join(parts) + "\n"


def main():
    path = ROOT / "figures" / "force.svg"
    path.write_text(draw(load()["ehime"]), encoding="utf8", newline="\n")
    print(path)


if __name__ == "__main__":
    main()
