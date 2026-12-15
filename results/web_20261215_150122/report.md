# 接觸溫升分析報告

- 產生時間：2026-12-15 15:03
- 觸摸起點判定：temperature
- Tm 視窗：接觸前 3–0.5 s；Tc 視窗：接觸後 3–6 s
- 皮膚熱滲透率 e_s = 1100 W·s^0.5·m^-2·K^-1；未量到手指溫度時 Ts = 33 °C

## 重複性與理論比較（依冷感指數排序，1 = 最冷）

| rank_coldest | material | n | dT_mean | dT_sd | dT_cv_pct | dT_pred | dT_rel_err_pct | I_meas_mean | I_meas_sd | I_theory | e_s_eff_median |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | aluminum | 9 | 1.72 | 1.43 | 83.0 | 0.33 | 427.5 | 76.1 | 20.2 | 95.6 | 4390 |
| 2 | stainless | 8 | 3.10 | 1.33 | 42.8 | 0.86 | 259.6 | 56.0 | 20.2 | 87.9 | 7344 |
| 3 | wood | 7 | 3.10 | 1.59 | 51.3 | 4.33 | -28.4 | 48.2 | 18.7 | 25.6 | 341 |

- ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)；I = 100·[1 − ΔT/(Ts−Tm)]，理論 I = 100·e_m/(e_s+e_m)
- e_s_eff：由實測 ΔT 反推的等效皮膚熱滲透率（= e_m·r/(1−r)，r = ΔT/(Ts−Tm)）。
  若各材質反推值差很多，代表模型假設（半無限體、理想接觸、NTC 即時響應）在該材質偏離較大。

## 統計檢定

- One-way ANOVA (ΔT ~ material): F = 2.56, p = 0.101
- Welch t-test  aluminum vs stainless: ΔT 1.72 vs 3.10 °C, t = -2.07, p = 0.0567, Cohen's d = -1.00
- Welch t-test  aluminum vs wood: ΔT 1.72 vs 3.10 °C, t = -1.79, p = 0.0973, Cohen's d = -0.91
- Welch t-test  stainless vs wood: ΔT 3.10 vs 3.10 °C, t = 0.01, p = 0.996, Cohen's d = 0.00
- 實測 vs 理論 ΔT（逐次）：Pearson r = 0.408, p = 0.0478, RMSE = 2.11 °C
- 按壓力 vs 標準化溫升（ΔT/ΔT_pred）：Spearman ρ = 0.03, p = 0.897

## 品質旗標（3 / 24 次接觸）

- baseline_drift：接觸前基線斜率 > 0.03 °C/s（上一次觸摸的熱還沒散，建議延長間隔）
- not_equilibrated：材質溫度與環境 NTC 相差 > 1 °C
- small_Ts-Tm：手指與材質溫差 ≤ 2 °C，指數不穩定
- released_before_window：手指在 Tc 視窗結束前就放開（FSR 判定）

圖表：timeseries_*.png、aligned_curves.png、model_comparison.png；逐次資料：events.csv
