# 接觸溫升分析報告

- 產生時間：2026-12-14 18:26
- 觸摸起點判定：fsr
- Tm 視窗：接觸前 3–0.5 s；Tc 視窗：接觸後 3–6 s
- 皮膚熱滲透率 e_s = 1100 W·s^0.5·m^-2·K^-1；未量到手指溫度時 Ts = 33 °C

## 重複性與理論比較（依冷感指數排序，1 = 最冷）

| rank_coldest | material | n | dT_mean | dT_sd | dT_cv_pct | dT_pred | dT_rel_err_pct | I_meas_mean | I_meas_sd | I_theory | e_s_eff_median |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | aluminum | 10 | 0.31 | 0.04 | 12.1 | 0.32 | -2.4 | 95.7 | 0.4 | 95.6 | 1115 |
| 2 | acrylic | 10 | 4.79 | 0.57 | 12.0 | 4.55 | 5.3 | 30.7 | 5.4 | 34.3 | 1349 |
| 3 | wood | 10 | 5.20 | 0.62 | 12.0 | 5.12 | 1.7 | 24.3 | 5.2 | 25.6 | 1112 |

- ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)；I = 100·[1 − ΔT/(Ts−Tm)]，理論 I = 100·e_m/(e_s+e_m)
- e_s_eff：由實測 ΔT 反推的等效皮膚熱滲透率（= e_m·r/(1−r)，r = ΔT/(Ts−Tm)）。
  若各材質反推值差很多，代表模型假設（半無限體、理想接觸、NTC 即時響應）在該材質偏離較大。

## 統計檢定

- One-way ANOVA (ΔT ~ material): F = 306.11, p = 2.8e-19
- Welch t-test  aluminum vs acrylic: ΔT 0.31 vs 4.79 °C, t = -24.60, p = 1.28e-09, Cohen's d = -11.00
- Welch t-test  aluminum vs wood: ΔT 0.31 vs 5.20 °C, t = -24.73, p = 1.24e-09, Cohen's d = -11.06
- Welch t-test  acrylic vs wood: ΔT 4.79 vs 5.20 °C, t = -1.52, p = 0.147, Cohen's d = -0.68
- 實測 vs 理論 ΔT（逐次）：Pearson r = 0.992, p = 9.89e-27, RMSE = 0.31 °C
- 按壓力 vs 標準化溫升（ΔT/ΔT_pred）：Spearman ρ = 0.89, p = 4.39e-11

## 品質旗標（0 / 30 次接觸）

- baseline_drift：接觸前基線斜率 > 0.03 °C/s（上一次觸摸的熱還沒散，建議延長間隔）
- not_equilibrated：材質溫度與環境 NTC 相差 > 1 °C
- small_Ts-Tm：手指與材質溫差 ≤ 2 °C，指數不穩定
- released_before_window：手指在 Tc 視窗結束前就放開（FSR 判定）

圖表：timeseries_*.png、aligned_curves.png、model_comparison.png；逐次資料：events.csv
