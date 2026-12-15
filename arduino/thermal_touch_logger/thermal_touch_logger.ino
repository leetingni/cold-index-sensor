/*
 * 摸得出的溫度：NTC 接觸溫升＋FSR 力道 取樣與串流程式
 * ------------------------------------------------------------
 * 硬體（對應電路圖）
 *   ADS1115 (I2C 0x48, ADDR→GND)  VDD=5V, SDA→A4, SCL→A5
 *     A0 = NTC1 鋁片 (Al)       → 網站 A. 青銅鼎
 *     A1 = NTC2 木頭 (Wood)     → 網站 B. 古木雕
 *     A2 = NTC3 不鏽鋼 (Steel)  → 網站 C. 青花瓷
 *     A3 = NTC4 手指 (Finger)
 *     每顆：+5V — 10kΩ — (量測點, 4.7µF 到 GND) — NTC — GND
 *   Uno A1 = FSR402 分壓點（FSR 到 +5V、10kΩ 到 GND、0.1µF 濾波）
 *
 * 輸出模式（115200 bps，每 100 ms 一列）
 *   W 網站模式（開機預設，給 thermal.html）
 *     Time_ms,T_Mat1,T_Mat2,T_Mat3,T_Amb,T_Finger,FSR_Delta,FSR_Pressed
 *     溫度 = 已校正的攝氏溫度（R25 來自 results/cal/calibration.json）
 *     T_Finger 給網站判斷「手指 NTC 已超過 29 °C，可以放開」
 *     沒接或讀不到的溫度送 -999（網站會顯示「未接」）
 *     FSR_Delta = FSR 原始值 − 開機歸零值（0–1023），FSR_Pressed = Delta > 40
 *   V 分析模式（給 Python record / analyze）
 *     t_ms,Al,Wood,Steel,Finger,FSR   （NTC 欄 = 電壓 V，FSR = ADC 原始值）
 *
 * 序列埠指令（送一個字元）
 *   W : 切換到網站模式      V : 切換到分析模式（Python record 會自動送）
 *   H : 重送目前模式的欄名列  Z : FSR 重新歸零（請先放開 FSR）
 *
 * 注意：網站和 Python record 不能同時開同一個序列埠。
 * 需要函式庫：Adafruit ADS1X15（程式庫管理員搜尋 "ADS1X15"）
 */
#include <Wire.h>
#include <Adafruit_ADS1X15.h>

// ---------------- 參數 ----------------
const uint32_t SAMPLE_PERIOD_MS = 100;  // 取樣週期 100 ms = 10 Hz
const uint8_t  NTC_AVG = 8;             // 每個 NTC 通道每次取樣連讀次數
const uint8_t  FSR_AVG = 8;             // FSR 連讀次數
const uint8_t  FSR_PIN = A1;
const uint8_t  ADS_ADDR = 0x48;
const int      FSR_PRESS_DELTA = 40;    // 與 thermal.html 相同：Delta > 40 算有按

// 手上沒有環境 NTC：A3 是手指。若之後改把 A3 拿去量環境，改成 true
const bool A3_IS_AMBIENT = false;

// 溫度換算（網站模式用）
const float VCC = 5.0;          // 分壓電路供電
const float R_FIXED = 10000.0;  // 10 kΩ 固定電阻
const float NTC_B = 3950.0;
const float NTC_T0 = 298.15;    // 25 °C in K
// 各通道 R25，來自 calibration.json（室溫水單點校正）。重新校正後請一起更新
const float NTC_R0[4] = {9977.5, 9975.9, 10027.2, 10019.6};  // Al, Wood, Steel, Finger

const char* HEADER_V = "t_ms,Al,Wood,Steel,Finger,FSR";
const char* HEADER_W = "Time_ms,T_Mat1,T_Mat2,T_Mat3,T_Amb,T_Finger,FSR_Delta,FSR_Pressed";
const uint8_t N_NTC = 4;

Adafruit_ADS1115 ads;
bool webMode = true;
int fsrBaseline = 0;
uint32_t nextSample = 0;
uint32_t t0 = 0;

float readNtcVolts(uint8_t ch) {
  long sum = 0;
  for (uint8_t i = 0; i < NTC_AVG; i++) {
    sum += ads.readADC_SingleEnded(ch);
  }
  // GAIN_ONE：±4.096 V，1 LSB = 0.125 mV
  return (sum / (float)NTC_AVG) * 0.000125f;
}

float readFsr() {
  long sum = 0;
  for (uint8_t i = 0; i < FSR_AVG; i++) {
    sum += analogRead(FSR_PIN);
  }
  return sum / (float)FSR_AVG;
}

// 回傳 °C；斷線（接近 0 V 或接近 Vcc）回傳 -999
float voltsToCelsius(float v, uint8_t ch) {
  if (v < 0.05f || v > VCC - 0.05f) return -999.0f;
  float r = R_FIXED * v / (VCC - v);  // NTC 在 GND 側
  float invT = 1.0f / NTC_T0 + log(r / NTC_R0[ch]) / NTC_B;
  float t = 1.0f / invT - 273.15f;
  return (t < -40.0f || t > 125.0f) ? -999.0f : t;
}

void tareFsr() {
  long s = 0;
  for (uint8_t i = 0; i < 10; i++) { s += (long)readFsr(); delay(5); }
  fsrBaseline = (int)(s / 10);
  Serial.print(F("# FSR baseline = "));
  Serial.println(fsrBaseline);
}

void printHeader() {
  Serial.println(webMode ? HEADER_W : HEADER_V);
}

void handleCommand() {
  while (Serial.available()) {
    char c = Serial.read();
    if (c == 'H' || c == 'h') {
      printHeader();
    } else if (c == 'W' || c == 'w' || c == 'C' || c == 'c') {
      webMode = true;
      Serial.println(F("# mode: web (calibrated celsius)"));
      printHeader();
    } else if (c == 'V' || c == 'v') {
      webMode = false;
      Serial.println(F("# mode: voltage"));
      printHeader();
    } else if (c == 'Z' || c == 'z') {
      tareFsr();
    }
  }
}

void setup() {
  Serial.begin(115200);
  Wire.begin();
  Wire.setClock(400000);  // I2C 400 kHz，加快讀取

  if (!ads.begin(ADS_ADDR)) {
    // 找不到 ADS1115：每秒提示一次（檢查 SDA/SCL、VDD、ADDR 接線）
    while (true) {
      Serial.println(F("# ERROR: ADS1115 not found at 0x48"));
      delay(1000);
    }
  }
  ads.setGain(GAIN_ONE);                 // ±4.096 V（0 °C 時約 3.8 V，仍在範圍內）
  ads.setDataRate(RATE_ADS1115_860SPS);  // 快速轉換，再用多次平均降低雜訊

  tareFsr();  // 開機時請不要按 FSR
  printHeader();
  t0 = millis();
  nextSample = t0;
}

void loop() {
  handleCommand();

  uint32_t now = millis();
  if ((int32_t)(now - nextSample) < 0) return;
  nextSample += SAMPLE_PERIOD_MS;
  // 如果落後超過一個週期（例如序列埠阻塞），直接跳到下一個整數週期，避免連續補送
  if ((int32_t)(now - nextSample) > (int32_t)SAMPLE_PERIOD_MS) {
    nextSample = now + SAMPLE_PERIOD_MS;
  }

  uint32_t tStamp = now - t0;
  float v[N_NTC];
  for (uint8_t ch = 0; ch < N_NTC; ch++) {
    v[ch] = readNtcVolts(ch);
  }
  float fsr = readFsr();

  Serial.print(tStamp);
  if (webMode) {
    float tA3 = voltsToCelsius(v[3], 3);
    int delta = max(0, (int)(fsr + 0.5f) - fsrBaseline);
    for (uint8_t ch = 0; ch < 3; ch++) {
      Serial.print(',');
      Serial.print(voltsToCelsius(v[ch], ch), 3);
    }
    Serial.print(',');
    Serial.print(A3_IS_AMBIENT ? tA3 : -999.0f, 3);   // T_Amb
    Serial.print(',');
    Serial.print(A3_IS_AMBIENT ? -999.0f : tA3, 3);   // T_Finger
    Serial.print(',');
    Serial.print(delta);
    Serial.print(',');
    Serial.println(delta > FSR_PRESS_DELTA ? 1 : 0);
  } else {
    for (uint8_t ch = 0; ch < N_NTC; ch++) {
      Serial.print(',');
      Serial.print(v[ch], 6);
    }
    Serial.print(',');
    Serial.println(fsr, 1);
  }
}
