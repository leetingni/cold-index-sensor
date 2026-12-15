/*
 * FSR402 接線與力道測試程式
 * ------------------------------------------------------------
 * 用途：檢查 FSR 有沒有接好、看按壓時讀值多大，幫忙決定 thermal.html 的「碎裂紅線」。
 * 不需要 ADS1115，也不需要任何函式庫，直接上傳到 Uno 即可。
 *
 * 正確接法（分壓電路）
 *   +5V ── FSR402 ── A1 ── 10kΩ ── GND      （A1 到 GND 可再並一顆 0.1µF）
 *   沒按：A1 ≈ 0；越用力，A1 讀值越大（最大約 900 多）
 *
 * 輸出（115200 bps，每 100 ms 一列）
 *   raw   : A1 的 ADC 原始值（0–1023，8 次平均）
 *   V     : A1 電壓
 *   R_fsr : 由分壓反推的 FSR 電阻
 *   F≈    : 由 FSR402 規格曲線粗估的力（N），只能當參考
 *   delta : raw − 開機時的歸零值，就是 thermal.html 收到的 FSR_Delta
 *   bar   : 文字長條，| 是網站預設紅線 550
 *   每 5 秒會印一次 A0–A5 的變化範圍與診斷，方便找出 FSR 是不是插到別的腳位。
 *
 * 序列埠指令（送一個字元）
 *   Z : 重新歸零（請先放開 FSR）
 *   P : 切換 Serial Plotter 模式（只輸出數字，給「序列繪圖家」畫圖）
 *   L : 紅線 +20     l : 紅線 −20（只影響這支程式的顯示）
 */

const uint8_t  FSR_PIN = A1;
const uint8_t  AVG_N = 8;
const uint32_t PERIOD_MS = 100;
const uint32_t REPORT_MS = 5000;
const float    VCC = 5.0;
const float    R_PULLDOWN = 10000.0;
const int      PRESS_DELTA = 40;     // 與 thermal.html 模擬器相同：delta > 40 視為有按

int  limitDelta = 550;               // thermal.html 預設的碎裂紅線
int  baseline = 0;
bool plotterMode = false;

// 每個類比腳位在統計區間內的最小、最大值（找出 FSR 真正接在哪一腳）
const uint8_t PINS[6] = {A0, A1, A2, A3, A4, A5};
int pinMin[6], pinMax[6];
int peakDelta = 0;
uint32_t nextSample = 0, nextReport = 0;

int readAvg(uint8_t pin) {
  long s = 0;
  for (uint8_t i = 0; i < AVG_N; i++) s += analogRead(pin);
  return (int)(s / AVG_N);
}

void resetStats() {
  for (uint8_t i = 0; i < 6; i++) { pinMin[i] = 1023; pinMax[i] = 0; }
  peakDelta = 0;
}

void tare() {
  long s = 0;
  for (uint8_t i = 0; i < 20; i++) { s += readAvg(FSR_PIN); delay(10); }
  baseline = (int)(s / 20);
  if (!plotterMode) {
    Serial.print(F("# 歸零完成：baseline = "));
    Serial.println(baseline);
    if (baseline > 100) {
      Serial.println(F("# [警告] 沒按卻有讀值：FSR 正被壓住，或 10kΩ 下拉電阻沒接到 GND"));
    }
  }
}

// 由規格曲線粗估力（與 web/index.html 相同的近似）
float estimateNewton(float v) {
  if (v < 0.02f) return 0.0f;
  float r = R_PULLDOWN * (VCC - v) / v;   // FSR 在 5V 側
  float g = 1e6f / r;                     // 電導 (µS)
  return (g <= 1000.0f) ? g / 80.0f : (g - 1000.0f) / 30.0f;
}

void printBar(int delta) {
  const uint8_t W = 40;
  int scale = max(limitDelta + 180, 500);
  int fill = constrain((long)delta * W / scale, 0, W);
  int mark = constrain((long)limitDelta * W / scale, 0, W - 1);
  Serial.print('[');
  for (uint8_t i = 0; i < W; i++) {
    if (i == mark) Serial.print('|');
    else Serial.print(i < fill ? '#' : '.');
  }
  Serial.print(']');
}

void report() {
  if (plotterMode) { resetStats(); return; }
  Serial.println(F("# ---- 過去 5 秒各腳位變化範圍（按壓 FSR 時看哪一腳在變） ----"));
  Serial.print(F("# "));
  int bestPin = -1, bestSpan = 0;
  for (uint8_t i = 0; i < 6; i++) {
    int span = pinMax[i] - pinMin[i];
    Serial.print('A'); Serial.print(i); Serial.print(':');
    Serial.print(pinMin[i]); Serial.print('-'); Serial.print(pinMax[i]);
    Serial.print(i < 5 ? F("  ") : F("\n"));
    // A4/A5 是 I2C（SDA/SCL），接 ADS1115 時會跳動，不列入判斷
    if (i < 4 && span > bestSpan) { bestSpan = span; bestPin = i; }
  }
  int a1Span = pinMax[1] - pinMin[1];
  Serial.print(F("# 診斷："));
  if (pinMax[1] <= 3) {
    Serial.println(F("A1 一直是 0。若你剛剛有按 FSR，代表 FSR 那一腳沒接到 5V，或 FSR 插在別的腳位。"));
    if (bestPin >= 0 && bestPin != 1 && bestSpan > 300) {
      Serial.print(F("#        A")); Serial.print(bestPin);
      Serial.println(F(" 有大幅變化，FSR 可能接在這一腳。"));
    } else {
      Serial.println(F("#        （其他腳位小幅跳動 <300 是沒接東西的浮接雜訊，可忽略）"));
    }
  } else if (pinMin[1] >= 1000) {
    Serial.println(F("A1 一直接近 1023：A1 被直接接到 5V（FSR 短路，或 10kΩ 沒接到 GND）。"));
  } else if (a1Span > 150 && peakDelta < PRESS_DELTA) {
    Serial.println(F("A1 亂跳但不像按壓：可能是浮接，檢查 10kΩ 是否確實接 GND。"));
  } else if (peakDelta >= PRESS_DELTA) {
    Serial.print(F("FSR 正常，有偵測到按壓。最大 delta = "));
    Serial.print(peakDelta);
    Serial.println(peakDelta > limitDelta ? F("（超過紅線，網站會判定碎裂）") : F("（未超過紅線）"));
  } else {
    Serial.println(F("A1 有讀值但沒有按壓變化。請用指腹按住 FSR 圓形感應區（不是尾巴）。"));
  }
  resetStats();
}

void handleCommand() {
  while (Serial.available()) {
    char c = Serial.read();
    if (c == 'Z' || c == 'z') tare();
    else if (c == 'P' || c == 'p') {
      plotterMode = !plotterMode;
      if (!plotterMode) Serial.println(F("# 文字模式"));
    }
    else if (c == 'L') { limitDelta += 20; if (!plotterMode) { Serial.print(F("# 紅線 = ")); Serial.println(limitDelta); } }
    else if (c == 'l') { limitDelta = max(20, limitDelta - 20); if (!plotterMode) { Serial.print(F("# 紅線 = ")); Serial.println(limitDelta); } }
  }
}

void setup() {
  Serial.begin(115200);
  delay(300);
  Serial.println(F("# FSR402 測試：請先不要碰 FSR，2 秒後歸零..."));
  delay(2000);
  tare();
  Serial.println(F("# 開始。指令：Z 重新歸零 / P 切換繪圖模式 / L、l 調整紅線"));
  Serial.println(F("# raw     V      R_fsr      F≈(N)  delta  狀態"));
  resetStats();
  nextSample = millis();
  nextReport = millis() + REPORT_MS;
}

void loop() {
  handleCommand();
  uint32_t now = millis();

  if ((int32_t)(now - nextSample) >= 0) {
    nextSample = now + PERIOD_MS;

    for (uint8_t i = 0; i < 6; i++) {
      int v = (i == 1) ? -1 : analogRead(PINS[i]);
      if (v >= 0) { pinMin[i] = min(pinMin[i], v); pinMax[i] = max(pinMax[i], v); }
    }
    int raw = readAvg(FSR_PIN);
    pinMin[1] = min(pinMin[1], raw); pinMax[1] = max(pinMax[1], raw);

    float v = raw * VCC / 1023.0f;
    int delta = max(0, raw - baseline);
    peakDelta = max(peakDelta, delta);
    float f = estimateNewton(v);

    if (plotterMode) {
      Serial.print(F("delta:")); Serial.print(delta);
      Serial.print(F(",limit:")); Serial.print(limitDelta);
      Serial.print(F(",force_x100:")); Serial.println(f * 100.0f, 0);
    } else {
      char buf[16];
      Serial.print(raw); Serial.print('\t');
      Serial.print(v, 3); Serial.print('\t');
      if (v < 0.02f) Serial.print(F("open    "));
      else { dtostrf(R_PULLDOWN * (VCC - v) / v, 8, 0, buf); Serial.print(buf); }
      Serial.print('\t');
      Serial.print(f, 2); Serial.print('\t');
      Serial.print(delta); Serial.print('\t');
      Serial.print(delta > limitDelta ? F("碎裂! ") : (delta > limitDelta * 0.7 ? F("太重  ") : (delta > PRESS_DELTA ? F("按壓  ") : F("--    "))));
      printBar(delta);
      Serial.println();
    }
  }

  if ((int32_t)(now - nextReport) >= 0) {
    nextReport = now + REPORT_MS;
    report();
  }
}
