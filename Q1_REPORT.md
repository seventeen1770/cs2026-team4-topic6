# Q1: 胸痛タイプ別の心疾患有病割合

## 目的

胸痛のタイプによって、心疾患の有病割合が異なるかを調べた。

## データと方法

- データ: `data/cleveland_clean.csv`（303人、14項目と派生した心疾患有無の列）
- 心疾患あり: `num` が1〜4、なし: `num` が0
- 胸痛タイプごとの有病割合と95% Wilson信頼区間を算出
- Pearsonのカイ二乗検定で、胸痛タイプと心疾患の有無の関連を検定
- `ca` に4件、`thal` に2件の欠損があるが、解析対象項目に欠損はなく303人全員を解析した

## 結果

| 胸痛タイプ | 心疾患あり / 対象者数 | 有病割合（95%信頼区間） |
|---|---:|---:|
| Typical angina（典型的狭心症） | 7 / 23 | 30.4%（15.6–50.9%） |
| Atypical angina（非典型的狭心症） | 9 / 50 | 18.0%（9.8–30.8%） |
| Non-anginal pain（非狭心症性疼痛） | 18 / 86 | 20.9%（13.7–30.7%） |
| Asymptomatic（無症候性） | 105 / 144 | 72.9%（65.1–79.5%） |

![胸痛タイプ別の心疾患有病割合。エラーバーは95% Wilson信頼区間を示す。](results/q1/prevalence_by_chest_pain.png)

胸痛タイプと心疾患の有無には統計的に有意な関連が認められた
（Pearson χ²(3) = 81.816, p = 1.252 × 10⁻¹⁷）。
心疾患の有病割合は、無症候性群で最も高かった。

## 結論と注意点

Clevelandデータでは、心疾患の有病割合は胸痛タイプによって異なっていた。
ただし、この結果は観察データにおける関連であり、因果関係を示すものではない。
また、この標本の割合を一般人口の有病率として解釈することはできない。

## 再実行

リポジトリのルートで以下を実行すると、清掃済みデータの生成と表・検定結果の再計算ができる。

```sh
python scripts/clean_cleveland.py data/processed.cleveland.data data/cleveland_clean.csv
python analysis_q1.py
```

解析スクリプトは、割合と95%信頼区間のCSV（[`summary.csv`](results/q1/summary.csv)）と上のグラフを `results/q1/` に出力する。

---

# Q1: Heart-Disease Prevalence by Chest-Pain Type

## Objective

To examine whether heart-disease prevalence differs among patients with different types of chest pain.

## Data and Methods

- Data: `data/cleveland_clean.csv` (303 patients, 14 source fields plus a derived heart-disease indicator)
- Heart disease was defined as `num` = 1–4; no heart disease as `num` = 0.
- Prevalence and 95% Wilson confidence intervals were calculated for each chest-pain type.
- A Pearson chi-square test assessed the association between chest-pain type and heart-disease status.
- `ca` had 4 missing values and `thal` had 2; the analysis variables were complete, so all 303 patients were included.

## Results

| Chest-pain type | Heart-disease cases / total | Prevalence (95% confidence interval) |
|---|---:|---:|
| Typical angina | 7 / 23 | 30.4% (15.6–50.9%) |
| Atypical angina | 9 / 50 | 18.0% (9.8–30.8%) |
| Non-anginal pain | 18 / 86 | 20.9% (13.7–30.7%) |
| Asymptomatic | 105 / 144 | 72.9% (65.1–79.5%) |

The figure above shows prevalence with 95% Wilson confidence intervals.

Heart-disease status was significantly associated with chest-pain type
(Pearson χ²(3) = 81.816, p = 1.252 × 10⁻¹⁷).
Prevalence was highest in the asymptomatic group.

## Conclusion and Limitations

In the Cleveland dataset, heart-disease prevalence differed by chest-pain type.
This is an association in observational data and does not establish causation.
These sample proportions should not be interpreted as population-wide prevalence.

## Reproducibility

Run these commands from the repository root to regenerate the cleaned data and reproduce the table and test results:

```sh
python scripts/clean_cleveland.py data/processed.cleveland.data data/cleveland_clean.csv
python analysis_q1.py
```
