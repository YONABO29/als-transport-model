# 軸索輸送の数理モデル

研究ノート『神経の先端まで、働ける酵素を届ける』の図と数値を再現する Python コードです。STMN2 の回復に伴う輸送の変化を仮定し、一時的な補助を終えた後に先端の活性酵素量がどう変わるかを比較します。

**未検証の仮説を使った数値実験です。** 患者データや実測値への当てはめはありません。出力から臨床効果、投与量、治療の順番は判断できません。

## 再現方法

Python 3.12 の仮想環境で、リポジトリのルートから実行します。

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python reproduce.py
```

`results/` に 2 枚の図、対応する CSV、検算用の `summary.json` を出力します。出力先は `python reproduce.py --out example` のように変更できます。同名の出力ファイルは上書きされます。

| 図 | 読み方 |
| --- | --- |
| `speed.png` | 速度を一律に正常の 80% から 100% に戻す仮定。活性を保ったまま届く割合の改善幅は、停止なしで最大 8.192 ポイント、元の所要時間の半分が停止なら最大約 3.874 ポイント。CSV は 0～1 の比率で保存。 |
| `recovery.png` | 補助終了を時刻 0 として 20 単位後まで比較。時間も量も無次元。CSV には補助なしの対照と 60 単位後の値も収録。 |

## 仮定と検算

`transport.py` では、届いた酵素 NMNAT2 が次の輸送を助けると仮定しています。この関係は未確認です。補助終了後も差が残り得るよう選んだ例では、先端の活性酵素量の安定平衡は 0.04662 と 0.53681、境界は 0.12852 です。

- 先端の酵素に依存しない経路の割合を 5% から 7% に変えると、平衡は一つになります。
- 補充応答に時定数 0.1 の遅れを入れると、同時開始・長さ 1.0 の例も低い状態に戻ります。
- `test_transport.py` では極値・平衡・感度に加え、DOP853 と固定刻み 0.001 の 4 次ルンゲクッタ法の結果を照合します。

式の導出と、到着率によってこのモデルを退けられる条件は [Methods (English)](METHODS.md) にまとめています。

## 研究ノートが参照した原著

1. [Baughn et al., Science (2023)](https://doi.org/10.1126/science.abq5622)　STMN2 と軸索再生
2. [Ellis et al., Brain (2026)](https://doi.org/10.1093/brain/awag222)　ストレス下の STMN2
3. [Beccari et al., PNAS (2025), 図 6](https://doi.org/10.1073/pnas.2502294122)　運動神経の小胞輸送
4. [Yang et al., Molecular Neurodegeneration (2024), 図 3～6](https://doi.org/10.1186/s13024-023-00690-9)　解糖と輸送
5. [Gilley & Coleman, PLOS Biology (2010)](https://doi.org/10.1371/journal.pbio.1000300)　NMNAT2 の補充
6. [Krus et al., Cell Reports (2022), 図 4](https://doi.org/10.1016/j.celrep.2022.111001)　感覚神経での反証候補
7. [Spiller et al., Acta Neuropathologica Communications (2016), 図 5](https://doi.org/10.1186/s40478-016-0377-5)　筋応答の回復

## 変更の提案とライセンス

モデルの変更を提案する際は、変更した仮定、実行環境、再現手順、結果の差を記載してください。患者の個人情報は含めないでください。

コードと付属文書は [MIT License](LICENSE) で公開しています。
