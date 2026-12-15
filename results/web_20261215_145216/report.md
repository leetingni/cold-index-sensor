# 接觸溫升分析報告

- 產生時間：2026-12-15 14:52
- 觸摸起點判定：temperature
- Tm 視窗：接觸前 3–0.5 s；Tc 視窗：接觸後 3–6 s
- 皮膚熱滲透率 e_s = 1100 W·s^0.5·m^-2·K^-1；未量到手指溫度時 Ts = 33 °C

## 重複性與理論比較（依冷感指數排序，1 = 最冷）

| rank_coldest | material | n | dT_mean | dT_sd | dT_cv_pct | dT_pred | dT_rel_err_pct | I_meas_mean | I_meas_sd | I_theory | e_s_eff_median |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | aluminum | 3 | 2.71 | 1.09 | 40.1 | 0.30 | 813.3 | 60.1 | 15.4 | 95.6 | 17687 |
| 2 | wood | 5 | 3.03 | 1.89 | 62.6 | 3.85 | -21.5 | 45.2 | 21.3 | 25.6 | 341 |
| 3 | stainless | 4 | 3.92 | 0.55 | 14.0 | 0.82 | 379.4 | 41.9 | 9.2 | 87.9 | 11231 |

- ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)；I = 100·[1 − ΔT/(Ts−Tm)]，理論 I = 100·e_m/(e_s+e_m)
- e_s_eff：由實測 ΔT 反推的等效皮膚熱滲透率（= e_m·r/(1−r)，r = ΔT/(Ts−Tm)）。
  若各材質反推值差很多，代表模型假設（半無限體、理想接觸、NTC 即時響應）在該材質偏離較大。

## 統計檢定

- One-way ANOVA (ΔT ~ material): F = 0.75, p = 0.498
- Welch t-test  aluminum vs stainless: ΔT 2.71 vs 3.92 °C, t = -1.78, p = 0.181, Cohen's d = -1.41
- Welch t-test  aluminum vs wood: ΔT 2.71 vs 3.03 °C, t = -0.30, p = 0.773, Cohen's d = -0.21
- Welch t-test  stainless vs wood: ΔT 3.92 vs 3.03 °C, t = 1.01, p = 0.361, Cohen's d = 0.64
- 實測 vs 理論 ΔT（逐次）：Pearson r = 0.294, p = 0.353, RMSE = 2.40 °C
- 按壓力 vs 標準化溫升（ΔT/ΔT_pred）：Spearman ρ = -0.02, p = 0.946

## 品質旗標（2 / 12 次接觸）

- baseline_drift：接觸前基線斜率 > 0.03 °C/s（上一次觸摸的熱還沒散，建議延長間隔）
- not_equilibrated：材質溫度與環境 NTC 相差 > 1 °C
- small_Ts-Tm：手指與材質溫差 ≤ 2 °C，指數不穩定
- released_before_window：手指在 Tc 視窗結束前就放開（FSR 判定）

圖表：timeseries_*.png、aligned_curves.png、model_comparison.png；逐次資料：events.csv
