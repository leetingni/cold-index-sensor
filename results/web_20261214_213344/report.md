# 接觸溫升分析報告

- 產生時間：2026-12-14 21:37
- 觸摸起點判定：temperature
- Tm 視窗：接觸前 3–0.5 s；Tc 視窗：接觸後 3–6 s
- 皮膚熱滲透率 e_s = 1100 W·s^0.5·m^-2·K^-1；未量到手指溫度時 Ts = 33 °C

## 重複性與理論比較（依冷感指數排序，1 = 最冷）

| rank_coldest | material | n | dT_mean | dT_sd | dT_cv_pct | dT_pred | dT_rel_err_pct | I_meas_mean | I_meas_sd | I_theory | e_s_eff_median |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | stainless | 1 | 3.51 | — | — | 0.48 | 623.6 | 12.5 | — | 87.9 | 55844 |
| 2 | wood | 1 | 4.55 | — | — | 3.87 | 17.6 | 12.5 | — | 25.6 | 2653 |
| 3 | aluminum | 1 | 4.63 | — | — | 0.21 | 2077.6 | 4.4 | — | 95.6 | 519348 |

- ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)；I = 100·[1 − ΔT/(Ts−Tm)]，理論 I = 100·e_m/(e_s+e_m)
- e_s_eff：由實測 ΔT 反推的等效皮膚熱滲透率（= e_m·r/(1−r)，r = ΔT/(Ts−Tm)）。
  若各材質反推值差很多，代表模型假設（半無限體、理想接觸、NTC 即時響應）在該材質偏離較大。

## 統計檢定

- 實測 vs 理論 ΔT（逐次）：Pearson r = 0.385, p = 0.748, RMSE = 3.12 °C

## 品質旗標（0 / 3 次接觸）

- baseline_drift：接觸前基線斜率 > 0.03 °C/s（上一次觸摸的熱還沒散，建議延長間隔）
- not_equilibrated：材質溫度與環境 NTC 相差 > 1 °C
- small_Ts-Tm：手指與材質溫差 ≤ 2 °C，指數不穩定
- released_before_window：手指在 Tc 視窗結束前就放開（FSR 判定）

圖表：timeseries_*.png、aligned_curves.png、model_comparison.png；逐次資料：events.csv
