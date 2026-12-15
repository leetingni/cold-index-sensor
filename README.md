# cold-index-sensor：摸得出的溫度

用 NTC 熱敏電阻量手指碰觸不同材質（鋁、木頭、不鏽鋼）時接觸面的溫升，算出「冷感指數」，並用 FSR 壓力感測器判斷力道會不會讓文物碎裂，做成博物館互動導覽的展示網站。

- **硬體**：Arduino Uno + ADS1115，4 顆 NTC（鋁、木頭、不鏽鋼、手指），FSR402 接 Uno A1
- **展示網站**：`web/thermal.html`，用 Web Serial 直接讀 Arduino，3D 文物互動、體驗步驟、即時冷感指數
- **分析程式**：`analysis/thermal_touch_analysis.py`，實作構想書「八、數據分析模型」：校正、觸摸偵測、ΔT、冷感指數、統計檢定與圖表

## 資料夾結構

```
arduino/
  thermal_touch_logger/   主程式：4 顆 NTC + FSR 串流（網站模式 / 分析模式）
  fsr_test/               FSR 接線與力道測試
analysis/
  thermal_touch_analysis.py
web/
  thermal.html            展示網站（目前使用的版本）
  legacy/index.html       第一版網站（2D，保留參考）
data/
  cal_room.csv            室溫水相對校正
  session1.csv, session2.csv   用 Python record 錄的實驗（第三片當時還是壓克力）
  web_exports/            網站「匯出 CSV」的檔案
results/
  cal/                    校正結果（calibration.json）
  session2*/, web_*/      每次分析的報告、表格與圖
demo/                     模擬資料與範例結果（不能放進報告）
```

所有指令都在 repo 根目錄執行。安裝套件：

```bash
pip install -r requirements.txt
```

## Arduino 程式

`arduino/thermal_touch_logger/thermal_touch_logger.ino`：用 Arduino IDE 開啟並上傳到 Uno，需要安裝 Adafruit ADS1X15 函式庫。

- ADS1115 的 A0–A3 依序接鋁、木頭、不鏽鋼、手指 NTC，FSR 接 Uno A1，接法和電路圖相同。（第三片原本是壓克力，已改成不鏽鋼板，欄名從 `Acrylic` 改成 `Steel`。）
- 每 100 ms 輸出一列，每個 NTC 通道連讀 8 次取平均（860 SPS，增益 ±4.096 V）。
- 開機預設是**網站模式**，輸出 `thermal.html` 讀的格式：
  `Time_ms,T_Mat1,T_Mat2,T_Mat3,T_Amb,T_Finger,FSR_Delta,FSR_Pressed`。
  溫度已經套用 `results/cal/calibration.json` 的 R25（寫在程式裡的 `NTC_R0`，重新校正後要一起改）。
  A3 是手指 NTC，所以 `T_Amb` 送 -999（網站的環境欄會顯示 --）；之後若改成量環境，把 `A3_IS_AMBIENT` 改成 `true`。
  `FSR_Delta` 是 FSR 原始值減掉開機時的歸零值，所以**開機時不要按 FSR**；在序列埠輸入 `Z` 可以重新歸零。
- 輸入 `V` 切到分析模式（輸出電壓，就是下面的格式），輸入 `W` 切回網站模式。`record` 開始時會自動送 `V`，不用手動切。
- 網站、`record`、Arduino IDE 的序列埠監控視窗和 Serial Plotter 一次只能有一個連著 Arduino。

## 展示網站 web/thermal.html

Web Serial 只能在 `http://localhost` 下使用（直接雙擊 HTML 檔不行），所以先開一個本機伺服器：

```bash
cd web && python3 -m http.server 8766 --bind 127.0.0.1
```

再用 Chrome 或 Edge 打開 http://localhost:8766/thermal.html ，按「連接 Arduino」選序列埠。3D 模型用 CDN 載入 Three.js，第一次開啟需要網路。

- 3D 展台上方的手指提示列會即時顯示手指 NTC 的溫度：
  按住時顯示「請繼續按住」和還差幾度；超過門檻（預設 29 °C）會變綠、響一聲並提示「可以放開了」；
  放開後記下這次的最高溫當作 Ts，冷感指數就用它計算（還沒量過時用 34 °C）。在門檻前放開會提示「放開太早了」。
- ⚙️ 靈敏度微調可以改手指放開溫度、各材質的滿進度 ΔT、FSR 碎裂紅線。
- 🧪 離線模擬裡的「按住【手指 NTC】」可以不接硬體測試這個流程。
- 上方「體驗步驟」：連線 → 等材質溫度穩定（每片 5 秒內變化 < 0.05 °C）→ 量手指 Ts → 摸鋁、木、不鏽鋼 → 比較冷感指數。前一步做完才會解鎖下一步；步驟 4–6 同時開放，**點哪張卡片就做哪種材質**，三種都完成才進入比較。做完的步驟會劃掉；「下一位體驗者」會清掉這位的結果。
- 右側「冷感指數」：每次觸摸取接觸前平均當 Tm、接觸後 3–6 秒平均當 Tc（6 秒內就持平時用持平溫度），算 ΔT 和 I，並和理論值比較。
- 摸材質的步驟在**溫度持平或按滿 10 秒**時完成：持平＝接觸後每秒取一次讀值（1 秒平均），連續 3 次讀值的變化 < 0.03 °C。完成前就放手會提示再摸一次。3D 文物也在這時才完成。
- 觸摸前那片材質要**降回室溫**（步驟 2 記下的基線 +0.3 °C 以內）才算數；還沒降溫時卡片會顯示還高幾度，這時摸的不會被記錄，避免 Tm 偏高讓冷感指數失真。
- 冷感指數的 Tc 固定用接觸後 3–6 秒平均（構想書的定義）；持平門檻只決定步驟何時完成。不建議把門檻調得更嚴：沒人碰時每秒讀值本身就有約 0.005 °C 的變化，0.001 幾乎不可能達到，而且等越久 NTC 被手指捂得越熱，反而偏離理論值。
- 青花瓷碎裂的 FSR 紅線預設 550（FSR_Delta，最大 1023），可在 ⚙️ 靈敏度微調修改。

### 存檔與分析網站資料

1. 做完後按「📥 匯出 CSV」，Chrome 會存成 `下載/thermal_web_年月日_時分秒.csv`，再搬到 `data/web_exports/`。**重新整理網頁前一定要先匯出**，網頁不會自己存檔；沒重新整理時，下一次匯出會包含之前的全部資料。
2. 檔案前面是原始資料（已校正的 °C），檔尾以 `#` 開頭的幾行是網站算的每次觸摸結果（Tm、Tc、ΔT、Ts、I）。
3. 可以直接用分析程式分析，程式會自動認出網站格式，不需要 `--cal`。FSR 只裝在不鏽鋼上時，加 `--event-source temperature` 改用溫度判斷觸摸：

```bash
python3 analysis/thermal_touch_analysis.py analyze data/web_exports/thermal_web_20261215_150122.csv --event-source temperature --out results/web_20261215_150122
```

## FSR 測試程式

`arduino/fsr_test/fsr_test.ino`：單獨檢查 FSR 接線與力道，不需要 ADS1115 和任何函式庫。上傳後打開序列埠監控視窗（115200）：

- 每 0.1 秒顯示 A1 原始值、電壓、FSR 電阻、粗估力（N）、`delta`（就是網站收到的 `FSR_Delta`），以及一條以紅線 550 為標記的文字長條。
- 每 5 秒列出 A0–A5 的變化範圍並給診斷，例如「A1 一直是 0」「A1 接近 1023」「A1 浮接亂跳」，如果 FSR 插錯腳位也會指出是哪一腳在變。
- 指令：`Z` 重新歸零、`P` 切到 Serial Plotter 模式、`L`/`l` 把紅線加減 20。
- 用它量「正常輕摸」和「太用力」各自的 `delta`，再把 `thermal.html` ⚙️ 靈敏度微調裡的「青花瓷碎裂 FSR 紅線」設在兩者之間。
- 測完要把 `thermal_touch_logger` 重新上傳回去。

## Arduino 送出的格式

每 100 ms 送出一列 CSV，開頭先送一列欄名：

```
t_ms,Al,Wood,Steel,Finger,FSR
0,2.49810,2.49750,2.50120,2.50030,3
100,2.49800,2.49760,2.50110,2.50020,4
```

- NTC 欄位建議送「電壓 (V)」，溫度換算交給 Python 做，這樣才能套用校正結果。
  如果送其他種類的值，用 `--input` 指定：`ads1115`（原始 count）、`uno`（0–1023）、`resistance`、`celsius`。
- `FSR` 欄位放 Uno A1 的原始值；有這一欄時，程式會用 FSR 判定觸摸起點，比溫度斜率更準。
- 可以多加一欄 `Ambient`（環境 NTC），程式會用它檢查材質片是否已經回到室溫。
- 欄名或材質不一樣時，用 `--materials "Al:aluminum,Wood:wood"` 指定。可用的材質有 aluminum、wood、stainless、acrylic、ceramic、bronze、marble。
- 第三片還是壓克力時錄的舊資料（例如 `data/session2.csv`），分析時要加 `--materials "Al:aluminum,Wood:wood,Acrylic:acrylic"`。
- 校正檔 `results/cal/calibration.json` 裡 `Steel` 和 `Acrylic` 是同一顆 NTC（A2），只是換貼到不鏽鋼板上，所以校正值相同。

## 流程

```bash
# 0) 先用模擬資料把流程跑一次（模擬結果不能放進報告）
python3 analysis/thermal_touch_analysis.py simulate --out demo

# 1) 校正：每個水浴各錄 30 秒，檔名後面加「:溫度計讀數」
python3 analysis/thermal_touch_analysis.py record --port /dev/cu.usbmodem14101 --duration 30 --out data/cal_ice.csv
python3 analysis/thermal_touch_analysis.py record --port /dev/cu.usbmodem14101 --duration 30 --out data/cal_room.csv
python3 analysis/thermal_touch_analysis.py record --port /dev/cu.usbmodem14101 --duration 30 --out data/cal_warm.csv
python3 analysis/thermal_touch_analysis.py calibrate data/cal_ice.csv:0.2 data/cal_room.csv:24.8 data/cal_warm.csv:45.1 --vcc 5.02 --out results/cal

# 1b) 沒有溫度計：相對校正。4 顆 NTC 泡在同一杯水裡，以它們的平均值當參考，讓 4 顆彼此對齊
#     冰塊多、水少、攪拌均勻的冰水剛好是 0 °C，可以當作不需要溫度計的絕對參考點（可省略）
python3 analysis/thermal_touch_analysis.py calibrate data/cal_room.csv:mean --vcc 5.02 --out results/cal
python3 analysis/thermal_touch_analysis.py calibrate data/cal_ice.csv:0 data/cal_room.csv:mean data/cal_warm.csv:mean --vcc 5.02 --out results/cal

# 2) 記錄實驗資料（macOS 上用 ls /dev/cu.usbmodem* 找序列埠）
python3 analysis/thermal_touch_analysis.py record --port /dev/cu.usbmodem14101 --out data/session1.csv

# 3) 分析（一次可以放好幾個 session 檔）
python3 analysis/thermal_touch_analysis.py analyze data/session*.csv --cal results/cal/calibration.json --vcc 5.02 --out results

# 4) 主觀實驗：受測者的排序和儀器排序比較
python3 analysis/thermal_touch_analysis.py subjective data/subjective.csv --summary results/summary.csv
```

## 輸出

| 檔案 | 內容 |
|---|---|
| `events.csv` | 每一次接觸的 Tm、Tc、ΔT、Ts、理論 ΔT、冷感指數、反推的 e_s、最大升溫速率、t63、FSR 壓力、品質旗標 |
| `summary.csv` | 每種材質的 n、ΔT 平均 / SD / CV / 95% CI、理論誤差、冷感指數排名 |
| `report.md` | 摘要表、ANOVA、Welch t 檢定、實測與理論的相關係數和 RMSE、按壓力的影響 |
| `timeseries_*.png` | 原始溫度曲線，並標出 Tm 與 Tc 的取值視窗 |
| `aligned_curves.png` | 以觸摸起點對齊的每次曲線，畫出平均 ± SD，並和理論 ΔT 比較 |
| `model_comparison.png` | ΔT 實測 vs 理論、冷感指數排名、逐次散佈圖 |
| `calibration_*.{csv,png}` | 規格 B 值、擬合 B 參數式、Steinhart–Hart 在每個校正點的偏差 |

## 公式

- B 參數式：1/T = 1/T0 + ln(R/R0)/B；NTC 接在 GND 側時 R = R_fixed·V/(Vcc − V)
- ΔT = Tc − Tm，其中 Tm 是接觸前 3–0.5 s 的平均，Tc 是接觸後 3–6 s 的平均
- 理論值 ΔT_pred = e_s/(e_s+e_m)·(Ts − Tm)，熱滲透率 e = √(kρc)
- 冷感指數 I = 100·[1 − ΔT/(Ts − Tm)]，理論值 = 100·e_m/(e_s + e_m)
- 等效皮膚熱滲透率 e_s,eff = e_m·r/(1 − r)，r = ΔT/(Ts − Tm)

## 注意

- ADS1115 量的是絕對電壓，但分壓電路吃的是 USB 5 V（實際約 4.8–5.1 V），所以要用三用電表量實際的 Vcc，再用 `--vcc` 指定。
  校正和分析要用同一個 Vcc。Uno 的 ADC 是比例式量測，不受這個影響。
- 木頭回溫很慢。如果 `baseline_drift` 旗標很多，代表間隔 30 s 不夠，可以延長間隔，或加 `--drop-flagged` 排除這些接觸。
- 可以調整的參數都列在 `python3 analysis/thermal_touch_analysis.py analyze -h`，例如偵測門檻、Tm 與 Tc 的視窗、e_s。

## 目前狀況（2026-12-15）

- 網站的量測流程已經驗證可用：Tm 都在室溫、Ts 有量到、觸摸按滿 10 秒或持平才完成。
- **待解決：NTC 沒有貼緊金屬板。** 鋁和不鏽鋼的實測 ΔT（約 3–5 °C）比理論（0.3、0.8 °C）高很多，放手後要 10–20 秒才回溫；木頭則和理論大致吻合。NTC 要用導熱膏加薄 Kapton 膠帶貼緊，或嵌進板子的小孔裡。驗證方式：指腹蓋在鋁片的 NTC 上按 10 秒，ΔT 應小於 1 °C、放開後 2–3 秒回到原溫。
- FSR 不按時讀值停在約 100–140（被板子的重量壓到），板子擺好後要在序列埠輸入 `Z` 重新歸零。
