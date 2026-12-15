#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
摸得出的溫度：NTC 接觸溫升 數據分析模型
=========================================

對應構想書「八、數據分析模型」的五個部分：

  1. 溫度換算與校正   calibrate   — 三點（冰水 / 室溫水 / 溫水）校正每顆 NTC，
                                     擬合 B 參數式與 Steinhart–Hart，報告偏差
  2. 接觸事件擷取     analyze     — 找觸摸起點（FSR 或溫度斜率），
                                     Tm = 接觸前材質溫度，Tc = 接觸後 3–6 s 平均，ΔT = Tc − Tm
  3. 重複性           analyze     — 每種材質 ΔT 的平均、標準差、CV、95% CI
  4. 理論模型比較     analyze     — 半無限體接觸模型 ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)，
                                     並反推「等效皮膚熱滲透率」e_s,eff
  5. 冷感指數與主觀   analyze / subjective
                                   — I = 100·[1 − ΔT/(Ts−Tm)]，理論值 100·e_m/(e_s+e_m)；
                                     受測者排序與儀器排序的一致率、Kendall τ

另外附：
  record    — 從 Arduino 序列埠（115200 bps）記錄 CSV（需 pip install pyserial）
  simulate  — 產生模擬資料，用來在拿到真實數據前測試整條流程

資料格式（每 100 ms 一列，CSV，第一列為欄名）：
    t_ms,Al,Wood,Steel,Finger,FSR
    0,2.4981,2.4975,2.5012,2.5003,3
    100,2.4980,...
  - 時間欄：t_ms / time_ms / millis（毫秒）或 t_s / time_s / pc_time_s（秒）
  - NTC 欄：數值種類由 --input 指定（voltage / ads1115 / uno / resistance / celsius）
  - FSR 欄：原始 ADC 值（可省略；有的話優先用 FSR 判定觸摸起點）
  - 也可另有 Ambient 欄（環境參考 NTC，可省略）

用法範例：
    python3 analysis/thermal_touch_analysis.py simulate --out demo
    python3 analysis/thermal_touch_analysis.py calibrate demo/calibration.csv --out demo/cal
    python3 analysis/thermal_touch_analysis.py analyze demo/session.csv --cal demo/cal/calibration.json --out demo/result
    python3 analysis/thermal_touch_analysis.py subjective demo/subjective.csv --summary demo/result/summary.csv
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", message="Mean of empty slice")
warnings.filterwarnings("ignore", message="Degrees of freedom <= 0")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from scipy import stats as sps
except ImportError:  # scipy 只用在統計檢定，沒有也能跑
    sps = None

KELVIN = 273.15

# ---------------------------------------------------------------------------
# 1. 材料熱性質（文獻典型值，可依實際樣品修改）
#    熱滲透率 e = sqrt(k·ρ·c)  [W·s^0.5·m^-2·K^-1]
# ---------------------------------------------------------------------------
MATERIALS: dict[str, dict] = {
    #            k [W/m/K]  ρ [kg/m3]  c [J/kg/K]
    "aluminum": dict(k=237.0, rho=2700.0, c=897.0, label="Aluminum"),
    "wood":     dict(k=0.14,  rho=600.0,  c=1700.0, label="Wood"),     # 一般木材、垂直紋理
    "acrylic":  dict(k=0.19,  rho=1180.0, c=1470.0, label="Acrylic"),  # PMMA
    "stainless": dict(k=16.2, rho=7900.0, c=500.0,  label="Stainless steel"),  # 304 不鏽鋼
    "ceramic":  dict(k=1.5,   rho=2300.0, c=840.0,  label="Ceramic"),
    "bronze":   dict(k=60.0,  rho=8800.0, c=380.0,  label="Bronze"),
    "marble":   dict(k=2.8,   rho=2700.0, c=880.0,  label="Marble"),
}
E_SKIN_DEFAULT = 1100.0  # 皮膚熱滲透率（構想書使用值）

# 欄名 → 材質（預設對應電路圖：NTC1 鋁、NTC2 木頭、NTC3 不鏽鋼、NTC4 手指）
# 舊資料（第三片還是壓克力，欄名 Acrylic）請加 --materials "Al:aluminum,Wood:wood,Acrylic:acrylic"
DEFAULT_MATERIAL_MAP = "Al:aluminum,Wood:wood,Steel:stainless"
DEFAULT_FINGER_COL = "Finger"
DEFAULT_AMBIENT_COL = "Ambient"
DEFAULT_FSR_COL = "FSR"
DEFAULT_RECORD_COLUMNS = "t_ms,Al,Wood,Steel,Finger,FSR"

# 圖表配色（色盲安全的固定順序；顏色跟著材質走，不跟排名走）
SERIES_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
FINGER_COLOR = "#6a4ce2"
NEUTRAL = "#8a8a8a"
TEXT = "#333333"


def effusivity(material: str) -> float:
    p = MATERIALS[material]
    return math.sqrt(p["k"] * p["rho"] * p["c"])


def predict_dT(e_m: float, Ts, Tm, e_s: float = E_SKIN_DEFAULT):
    """半無限體接觸模型：界面溫度相對材質初溫的上升量。"""
    return e_s / (e_s + e_m) * (np.asarray(Ts) - np.asarray(Tm))


def cold_index_theory(e_m: float, e_s: float = E_SKIN_DEFAULT) -> float:
    return 100.0 * e_m / (e_s + e_m)


# ---------------------------------------------------------------------------
# 2. NTC 換算：原始值 → 電壓 → 電阻 → 溫度
# ---------------------------------------------------------------------------
@dataclass
class Circuit:
    vcc: float = 5.0          # 分壓電路供電（建議用三用電表量實際值）
    r_fixed: float = 10_000.0  # 10 kΩ 1% 精密電阻
    ntc_low: bool = True       # True：+5V—10kΩ—(量測點)—NTC—GND（電路圖接法）

    def raw_to_voltage(self, x, kind: str):
        x = np.asarray(x, dtype=float)
        if kind == "voltage":
            return x
        if kind == "mv":
            return x / 1000.0
        if kind == "uno":       # Uno 10-bit，參考電壓 = Vcc（比例式量測）
            return x / 1023.0 * self.vcc
        if kind == "ads1115":   # ADS1115 GAIN_ONE (±4.096 V)，1 LSB = 0.125 mV
            return x * 4.096 / 32768.0
        raise ValueError(f"不支援的原始值種類：{kind}")

    def voltage_to_resistance(self, v):
        v = np.asarray(v, dtype=float)
        v = np.where((v > 0) & (v < self.vcc), v, np.nan)  # 斷線/短路 → NaN
        if self.ntc_low:
            return self.r_fixed * v / (self.vcc - v)
        return self.r_fixed * (self.vcc - v) / v

    def resistance_to_voltage(self, r):
        r = np.asarray(r, dtype=float)
        if self.ntc_low:
            return self.vcc * r / (r + self.r_fixed)
        return self.vcc * self.r_fixed / (r + self.r_fixed)

    def to_resistance(self, x, kind: str):
        if kind == "resistance":
            return np.asarray(x, dtype=float)
        return self.voltage_to_resistance(self.raw_to_voltage(x, kind))


@dataclass
class NTCModel:
    model: str = "beta"   # "beta" 或 "sh"
    B: float = 3950.0
    R0: float = 10_000.0
    T0_C: float = 25.0
    a1: float = float("nan")  # Steinhart–Hart：1/T = a1 + a2·lnR + a3·(lnR)^3
    a2: float = float("nan")
    a3: float = float("nan")

    def r_to_celsius(self, r):
        r = np.asarray(r, dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            ln_r = np.log(r)
            if self.model == "sh":
                inv_t = self.a1 + self.a2 * ln_r + self.a3 * ln_r ** 3
            else:
                inv_t = 1.0 / (self.T0_C + KELVIN) + (ln_r - math.log(self.R0)) / self.B
            return 1.0 / inv_t - KELVIN

    def celsius_to_r(self, t_c):
        """B 參數式反函數（模擬資料用）。"""
        t_k = np.asarray(t_c, dtype=float) + KELVIN
        return self.R0 * np.exp(self.B * (1.0 / t_k - 1.0 / (self.T0_C + KELVIN)))


def load_calibration(path: str | None, model: str) -> dict[str, NTCModel]:
    if not path:
        return {}
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    out = {}
    for ch, d in data["channels"].items():
        if model == "sh" and d.get("sh"):
            out[ch] = NTCModel(model="sh", **d["sh"])
        else:
            out[ch] = NTCModel(model="beta", **d["beta"])
    return out


# ---------------------------------------------------------------------------
# 3. 讀檔
# ---------------------------------------------------------------------------
def _find_col(df: pd.DataFrame, name: str | None):
    if not name:
        return None
    lower = {c.lower().strip(): c for c in df.columns}
    return lower.get(name.lower().strip())


def _time_seconds(df: pd.DataFrame, fs: float) -> np.ndarray:
    for c in ("t_ms", "time_ms", "millis", "ms"):
        col = _find_col(df, c)
        if col is not None:
            t = df[col].to_numpy(float) / 1000.0
            return t - t[0]
    for c in ("t_s", "time_s", "t", "time", "pc_time_s"):
        col = _find_col(df, c)
        if col is not None:
            t = df[col].to_numpy(float)
            return t - t[0]
    return np.arange(len(df)) / fs


def parse_material_map(s: str) -> dict[str, str]:
    out = {}
    for item in s.split(","):
        item = item.strip()
        if not item:
            continue
        col, mat = item.split(":")
        mat = mat.strip().lower()
        if mat not in MATERIALS:
            raise SystemExit(f"未知材質 '{mat}'，可用：{', '.join(MATERIALS)}")
        out[col.strip()] = mat
    return out


@dataclass
class Session:
    name: str
    t: np.ndarray
    temps: dict[str, np.ndarray]       # 欄名 → °C
    material_of: dict[str, str]        # 材質欄名 → 材質 key
    finger: str | None
    ambient: str | None
    fsr: np.ndarray | None


# thermal.html「匯出 CSV」的欄名 → 分析用欄名
WEB_COLUMNS = {"T_Mat1": "Al", "T_Mat2": "Wood", "T_Mat3": "Steel",
               "T_Amb": "Ambient", "T_Finger": "Finger", "FSR_Delta": "FSR"}


def _from_web_export(df: pd.DataFrame) -> tuple[pd.DataFrame, bool]:
    """網站匯出檔（Time_ms,T_Mat1,…）：改成一般欄名；溫度已在 Arduino 換算並校正成 °C，-999 = 未接。"""
    if _find_col(df, "T_Mat1") is None:
        return df, False
    df = df.rename(columns={_find_col(df, k): v for k, v in WEB_COLUMNS.items() if _find_col(df, k)})
    for c in ("Al", "Wood", "Steel", "Ambient", "Finger"):
        if c in df.columns:
            x = pd.to_numeric(df[c], errors="coerce")
            df[c] = x.where(x > -100)
    # 連線瞬間的半截列：欄位不足（NaN）或時間不連續（比下一列大、比上一列小）→ 丟掉
    tcol = _find_col(df, "Time_ms")
    n0 = len(df)
    df = df.dropna(subset=[c for c in (tcol, "FSR") if c in df.columns]).reset_index(drop=True)
    t = pd.to_numeric(df[tcol], errors="coerce")
    for _ in range(3):
        ok = (t.diff().fillna(1) > 0) & ((t - t.shift(-1)).fillna(-1) < 0)
        if ok.all():
            break
        df, t = df[ok].reset_index(drop=True), t[ok].reset_index(drop=True)
    if len(df) < n0:
        print(f"  已排除 {n0 - len(df)} 列不完整或時間錯亂的資料（通常是連線瞬間的半截列）")
    if "Ambient" in df.columns and df["Ambient"].isna().all():
        df = df.drop(columns="Ambient")
    return df.drop(columns=[c for c in df.columns if c.lower() == "fsr_pressed"]), True


def load_session(path: Path, args) -> Session:
    df = pd.read_csv(path, comment="#")
    df.columns = [str(c).strip() for c in df.columns]
    df, web = _from_web_export(df)
    if web:
        print(f"  {path.name}：網站匯出格式，溫度已是校正後的 °C（不再套用 --cal）")
    inp = "celsius" if web else args.input
    t = _time_seconds(df, args.fs)

    circuit = Circuit(vcc=args.vcc, r_fixed=args.r_fixed, ntc_low=not args.ntc_high)
    cal = load_calibration(args.cal, args.cal_model)
    nominal = NTCModel(B=args.beta, R0=args.r0)

    mat_map = parse_material_map(args.materials)
    material_of, temps = {}, {}
    wanted = list(mat_map) + [args.finger, args.ambient]
    for want in wanted:
        col = _find_col(df, want)
        if col is None:
            continue
        x = pd.to_numeric(df[col], errors="coerce").to_numpy(float)
        if inp == "celsius":
            temps[col] = x
        else:
            r = circuit.to_resistance(x, inp)
            temps[col] = cal.get(col, cal.get(want, nominal)).r_to_celsius(r)
        if want in mat_map:
            material_of[col] = mat_map[want]

    missing = [m for m in mat_map if _find_col(df, m) is None]
    if missing:
        print(f"  [提醒] {path.name} 找不到材質欄：{missing}（已略過）")
    if not material_of:
        raise SystemExit(f"{path.name} 沒有任何材質欄位；目前欄名：{list(df.columns)}")

    fsr_col = _find_col(df, args.fsr)
    fsr = pd.to_numeric(df[fsr_col], errors="coerce").to_numpy(float) if fsr_col else None
    return Session(
        name=path.stem, t=t, temps=temps, material_of=material_of,
        finger=_find_col(df, args.finger) if _find_col(df, args.finger) in temps else None,
        ambient=_find_col(df, args.ambient) if _find_col(df, args.ambient) in temps else None,
        fsr=fsr,
    )


# ---------------------------------------------------------------------------
# 4. 訊號處理與接觸事件擷取
# ---------------------------------------------------------------------------
def smooth(y: np.ndarray, n: int) -> np.ndarray:
    s = pd.Series(y)
    s = s.rolling(n, center=True, min_periods=1).median()
    return s.rolling(n, center=True, min_periods=1).mean().to_numpy()


def window_mean(t, y, a, b) -> float:
    m = (t >= a) & (t < b) & np.isfinite(y)
    return float(np.mean(y[m])) if m.any() else float("nan")


def detect_temp_onsets(t, y, slope_thr, min_rise, refractory, rise_window=4.0, n_smooth=5):
    """溫度突然上升的時間點：平滑後斜率超過門檻，且 rise_window 內確實上升 ≥ min_rise。"""
    ys = smooth(y, n_smooth)
    slope = np.gradient(ys, t)
    above = slope > slope_thr
    edges = np.flatnonzero(above & ~np.r_[False, above[:-1]])
    onsets, last = [], -np.inf
    for i in edges:
        if t[i] - last < refractory:
            continue
        pre = window_mean(t, ys, t[i] - 2.0, t[i] - 0.3)
        j = np.searchsorted(t, t[i] + rise_window)
        if not np.isfinite(pre) or np.nanmax(ys[i:max(j, i + 1)]) - pre < min_rise:
            continue
        # 先找接下來 8 s 內最陡的上升點，再往回找到斜率降到 20% 的地方 = 真正接觸的起點
        # （避免手指靠近時的緩慢預熱被當成起點）
        j8 = max(np.searchsorted(t, t[i] + 8.0), i + 1)
        kp = i + int(np.nanargmax(slope[i:j8]))
        k = kp
        while k > 0 and slope[k - 1] > 0.2 * slope[kp] and t[kp] - t[k - 1] < 3.0:
            k -= 1
        if onsets and t[k] - t[onsets[-1]] < refractory:
            continue
        onsets.append(k)
        last = t[k]
    return onsets


def detect_fsr_presses(t, f, thr=None, min_dur=1.0, merge_gap=0.5):
    """FSR 按壓區段（遲滯門檻）。回傳 [(on_idx, off_idx), ...]，thr。"""
    f = np.nan_to_num(np.asarray(f, float), nan=np.nanmedian(f))
    base, top = np.percentile(f, 20), np.percentile(f, 99.5)
    if thr is None:
        if top - base < max(20.0, 0.05 * abs(base)):
            return [], None  # FSR 幾乎沒變化 → 視為沒有按壓資料
        thr = base + 0.3 * (top - base)
    thr_off = base + 0.5 * (thr - base)
    pressed, state = np.zeros(len(f), bool), False
    for i, v in enumerate(f):
        state = v > thr if not state else v > thr_off
        pressed[i] = state
    d = np.diff(np.r_[0, pressed.astype(int), 0])
    segs = list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))
    merged = []
    for on, off in segs:
        if merged and t[on] - t[merged[-1][1]] < merge_gap:
            merged[-1] = (merged[-1][0], off)
        else:
            merged.append((on, off))
    return [(a, b) for a, b in merged if t[b] - t[a] >= min_dur], thr


def finger_temperatures(sess: Session, args) -> list[tuple[float, float]]:
    """手指參考 NTC：每次按住時的平台溫度 Ts。回傳 [(onset_time, Ts), ...]。"""
    if sess.finger is None:
        return []
    t, y = sess.t, sess.temps[sess.finger]
    out = []
    for k in detect_temp_onsets(t, y, slope_thr=0.08, min_rise=1.0, refractory=20.0):
        m = (t >= t[k]) & (t <= t[k] + args.finger_hold)
        if m.sum() < 5:
            continue
        roll = pd.Series(y[m]).rolling(max(3, int(3 * args.fs)), min_periods=3).mean()
        out.append((float(t[k]), float(roll.max())))
    return out


def pick_ts(t_on: float, finger_events, default_ts: float) -> tuple[float, str]:
    before = [ts for (tf, ts) in finger_events if tf <= t_on]
    if before:
        return before[-1], "finger_ntc"
    if finger_events:
        return finger_events[0][1], "finger_ntc(after)"
    return default_ts, "default"


def extract_events(sess: Session, args) -> pd.DataFrame:
    t = sess.t
    finger_events = finger_temperatures(sess, args)
    low = [ts for _, ts in finger_events if ts < 30.0]
    if low:
        print(f"  [提醒] 手指 NTC 只升到 {max(low):.1f} °C，低於正常皮膚溫度（約 30–35 °C）。"
              f"可能按得不夠久或接觸不良；可用 --finger none --ts 33 改用固定手指溫度")
    b0, b1 = args.baseline_window
    c0, c1 = args.contact_window

    # --- 找觸摸起點 ---
    onsets: list[tuple[str, int, int | None]] = []  # (channel, onset_idx, off_idx)
    source = args.event_source
    presses = []
    if source in ("auto", "fsr") and sess.fsr is not None:
        presses, thr = detect_fsr_presses(t, sess.fsr, args.fsr_threshold)
        if presses:
            print(f"  FSR 門檻 = {thr:.1f}，偵測到 {len(presses)} 次按壓")
    if presses:
        source = "fsr"
        for on, off in presses:
            # 單一 FSR → 用「標準化溫升」最大的材質通道判定按的是哪一片
            best, best_score = None, -np.inf
            for ch, mat in sess.material_of.items():
                y = sess.temps[ch]
                tm = window_mean(t, y, t[on] - b0, t[on] - b1)
                tc = window_mean(t, y, t[on] + c0, t[on] + c1)
                exp_dt = max(float(predict_dT(effusivity(mat), 33.0, tm, args.e_skin)), 0.05)
                score = (tc - tm) / exp_dt
                if np.isfinite(score) and score > best_score:
                    best, best_score = ch, score
            if best is not None:
                onsets.append((best, on, off))
    else:
        if source == "fsr":
            print("  [提醒] 沒有可用的 FSR 資料，改用溫度斜率判定觸摸起點")
        source = "temperature"
        n_cm = 0
        for ch in sess.material_of:
            for k in detect_temp_onsets(t, sess.temps[ch], args.slope_threshold,
                                        args.min_rise, args.refractory):
                # 共模抑制：電源 (USB 5V) 抖動會讓所有通道同時「升溫」，真正的觸摸只有一片會升
                def rise(c):
                    y = sess.temps[c]
                    return window_mean(t, y, t[k] + 1, t[k] + 4) - window_mean(t, y, t[k] - b0, t[k] - b1)
                own = rise(ch)
                if not np.isfinite(own) or own < args.min_rise:
                    continue
                others = [rise(c) for c in sess.material_of if c != ch]
                others = [r for r in others if np.isfinite(r)]
                if others and np.mean(others) > 0.3 * own:
                    n_cm += 1
                    continue
                onsets.append((ch, k, None))
        if n_cm:
            print(f"  排除 {n_cm} 個所有通道同時上升的假觸摸（電源抖動）")

    # --- 每次接觸的指標 ---
    rows = []
    for ch, k, off in sorted(onsets, key=lambda x: x[1]):
        mat = sess.material_of[ch]
        y = sess.temps[ch]
        ys = smooth(y, 5)
        t_on = float(t[k])
        tm = window_mean(t, y, t_on - b0, t_on - b1)
        tc = window_mean(t, y, t_on + c0, t_on + c1)
        if not (np.isfinite(tm) and np.isfinite(tc)):
            continue
        ts, ts_src = pick_ts(t_on, finger_events, args.ts)
        e_m = effusivity(mat)
        dT = tc - tm
        span = ts - tm
        ratio = dT / span if span > 0 else np.nan
        dT_pred = float(predict_dT(e_m, ts, tm, args.e_skin))

        # 基線品質：接觸前是否已回到穩定（上一次觸摸的熱是否散掉）
        mb = (t >= t_on - b0) & (t < t_on - b1)
        base_slope = np.polyfit(t[mb], y[mb], 1)[0] if mb.sum() >= 3 else np.nan
        base_sd = float(np.nanstd(y[mb])) if mb.any() else np.nan
        t_amb = window_mean(t, sess.temps[sess.ambient], t_on - b0, t_on - b1) if sess.ambient else np.nan

        # 動態特徵：最大升溫速率、63% 上升時間
        mr = (t >= t_on) & (t <= t_on + c0)
        max_slope = float(np.nanmax(np.gradient(ys, t)[mr])) if mr.sum() > 2 else np.nan
        t63 = np.nan
        if dT > 0:
            hit = np.flatnonzero((t >= t_on) & (t <= t_on + c1) & (ys - tm >= 0.632 * dT))
            if hit.size:
                t63 = float(t[hit[0]] - t_on)

        flags = []
        if np.isfinite(base_slope) and abs(base_slope) > args.max_baseline_slope:
            flags.append("baseline_drift")
        if np.isfinite(t_amb) and abs(tm - t_amb) > 1.0:
            flags.append("not_equilibrated")
        if span <= 2.0:
            flags.append("small_Ts-Tm")
        if off is not None and t[off] - t_on < c1:
            flags.append("released_before_window")

        row = dict(
            session=sess.name, channel=ch, material=mat, onset_s=round(t_on, 2),
            Tm=tm, Tc=tc, dT=dT, Ts=ts, Ts_source=ts_src, Ts_minus_Tm=span,
            dT_pred=dT_pred, dT_err=dT - dT_pred,
            I_meas=100.0 * (1.0 - ratio) if np.isfinite(ratio) else np.nan,
            I_theory=cold_index_theory(e_m, args.e_skin),
            e_m=e_m,
            e_s_eff=e_m * ratio / (1.0 - ratio) if np.isfinite(ratio) and 0 < ratio < 1 else np.nan,
            max_slope=max_slope, t63=t63,
            baseline_slope=base_slope, baseline_sd=base_sd, T_ambient=t_amb,
            event_source=source, qc_flags=";".join(flags),
        )
        if sess.fsr is not None:
            end = t[off] if off is not None else t_on + c1
            row["press_s"] = float(end - t_on) if off is not None else np.nan
            row["fsr_mean"] = window_mean(t, sess.fsr, t_on + c0, min(end, t_on + c1) + 1e-9)
        rows.append(row)

    ev = pd.DataFrame(rows)
    if not ev.empty:
        ev.insert(3, "trial", ev.groupby("channel").cumcount() + 1)
    return ev, finger_events


# ---------------------------------------------------------------------------
# 5. 重複性、理論比較、統計
# ---------------------------------------------------------------------------
def summarize(ev: pd.DataFrame, e_skin: float) -> pd.DataFrame:
    rows = []
    for (ch, mat), g in ev.groupby(["channel", "material"], sort=False):
        n = len(g)
        sd = g.dT.std(ddof=1) if n > 1 else np.nan
        tcrit = sps.t.ppf(0.975, n - 1) if (sps is not None and n > 1) else 1.96
        rows.append(dict(
            channel=ch, material=mat, n=n,
            dT_mean=g.dT.mean(), dT_sd=sd,
            dT_cv_pct=100 * sd / g.dT.mean() if g.dT.mean() else np.nan,
            dT_ci95=tcrit * sd / math.sqrt(n) if n > 1 else np.nan,
            dT_pred=g.dT_pred.mean(),
            dT_err=g.dT.mean() - g.dT_pred.mean(),
            dT_rel_err_pct=100 * (g.dT.mean() - g.dT_pred.mean()) / g.dT_pred.mean(),
            I_meas_mean=g.I_meas.mean(), I_meas_sd=g.I_meas.std(ddof=1) if n > 1 else np.nan,
            I_theory=cold_index_theory(effusivity(mat), e_skin),
            Tm_mean=g.Tm.mean(), Ts_mean=g.Ts.mean(),
            e_m=effusivity(mat), e_s_eff_median=g.e_s_eff.median(),
            max_slope_mean=g.max_slope.mean(), t63_median=g.t63.median(),
        ))
    s = pd.DataFrame(rows).sort_values("I_meas_mean", ascending=False).reset_index(drop=True)
    s.insert(0, "rank_coldest", np.arange(1, len(s) + 1))
    return s


def group_tests(ev: pd.DataFrame) -> list[str]:
    lines = []
    groups = {m: g.dT.dropna().to_numpy() for m, g in ev.groupby("material", sort=False)}
    names = [m for m, v in groups.items() if len(v) >= 2]
    if sps is None:
        return ["（未安裝 scipy，略過統計檢定）"]
    if len(names) >= 3:
        f, p = sps.f_oneway(*[groups[m] for m in names])
        lines.append(f"One-way ANOVA (ΔT ~ material): F = {f:.2f}, p = {p:.3g}")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = groups[names[i]], groups[names[j]]
            tt, p = sps.ttest_ind(a, b, equal_var=False)
            pooled = math.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
            d = (a.mean() - b.mean()) / pooled if pooled > 0 else np.nan
            lines.append(f"Welch t-test  {names[i]} vs {names[j]}: "
                         f"ΔT {a.mean():.2f} vs {b.mean():.2f} °C, t = {tt:.2f}, p = {p:.3g}, Cohen's d = {d:.2f}")
    if len(ev) >= 3:
        r, p = sps.pearsonr(ev.dT_pred, ev.dT)
        lines.append(f"實測 vs 理論 ΔT（逐次）：Pearson r = {r:.3f}, p = {p:.3g}, "
                     f"RMSE = {math.sqrt(np.mean((ev.dT - ev.dT_pred) ** 2)):.2f} °C")
    if "fsr_mean" in ev and ev.fsr_mean.notna().sum() >= 5 and ev.fsr_mean.std() > 0:
        r, p = sps.spearmanr(ev.fsr_mean, ev.dT / ev.dT_pred, nan_policy="omit")
        lines.append(f"按壓力 vs 標準化溫升（ΔT/ΔT_pred）：Spearman ρ = {r:.2f}, p = {p:.3g}")
    return lines


# ---------------------------------------------------------------------------
# 6. 圖表
# ---------------------------------------------------------------------------
def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#bbbbbb")
    ax.tick_params(colors=TEXT, labelsize=9)
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)


def material_colors(materials) -> dict[str, str]:
    order = list(MATERIALS)
    return {m: SERIES_COLORS[order.index(m) % len(SERIES_COLORS)] for m in materials}


def plot_timeseries(sess: Session, ev: pd.DataFrame, finger_events, args, out: Path):
    chans = list(sess.material_of) + [c for c in (sess.finger, sess.ambient) if c]
    n = len(chans) + (sess.fsr is not None)
    fig, axes = plt.subplots(n, 1, figsize=(12, 1.9 * n + 0.6), sharex=True)
    axes = np.atleast_1d(axes)
    colors = material_colors(sess.material_of.values())
    b0, b1 = args.baseline_window
    c0, c1 = args.contact_window
    for ax, ch in zip(axes, chans):
        col = colors.get(sess.material_of.get(ch), FINGER_COLOR if ch == sess.finger else NEUTRAL)
        ax.plot(sess.t, sess.temps[ch], color=col, lw=1.2)
        ax.set_ylabel(f"{ch}\n(°C)", color=TEXT, fontsize=9)
        _style(ax)
        for _, e in ev[ev.channel == ch].iterrows():
            ax.axvspan(e.onset_s - b0, e.onset_s - b1, color=NEUTRAL, alpha=0.15, lw=0)
            ax.axvspan(e.onset_s + c0, e.onset_s + c1, color=col, alpha=0.18, lw=0)
            ax.annotate(f"{e.dT:+.2f}", (e.onset_s + c1, e.Tc), fontsize=7, color=TEXT,
                        xytext=(2, 2), textcoords="offset points")
        if ch == sess.finger:
            for tf, ts in finger_events:
                ax.annotate(f"Ts={ts:.1f}", (tf, ts), fontsize=7, color=TEXT,
                            xytext=(2, 2), textcoords="offset points")
    if sess.fsr is not None:
        ax = axes[-1]
        ax.plot(sess.t, sess.fsr, color=NEUTRAL, lw=1.0)
        ax.set_ylabel("FSR\n(raw)", color=TEXT, fontsize=9)
        _style(ax)
    for ax, ch in zip(axes, chans):
        for x in ev.loc[ev.channel == ch, "onset_s"]:
            ax.axvline(x, color="#999999", lw=0.5, ls="--")
    if sess.fsr is not None:
        for x in ev.onset_s:
            axes[-1].axvline(x, color="#999999", lw=0.5, ls="--")
    axes[-1].set_xlabel("Time (s)", color=TEXT)
    fig.suptitle(f"{sess.name}: temperature traces  (gray = baseline Tm, colored = "
                 f"{c0:g}–{c1:g} s contact window)", fontsize=10, color=TEXT)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_aligned(sessions: dict[str, Session], ev: pd.DataFrame, summary: pd.DataFrame, args, out: Path):
    mats = list(summary.material)
    colors = material_colors(mats)
    c0, c1 = args.contact_window
    grid = np.arange(-5, 15.01, 0.1)
    fig, axes = plt.subplots(1, len(mats), figsize=(4.2 * len(mats), 3.6), sharey=False)
    axes = np.atleast_1d(axes)
    for ax, mat in zip(axes, mats):
        traces = []
        for _, e in ev[ev.material == mat].iterrows():
            s = sessions[e.session]
            tt = s.t - e.onset_s
            m = (tt >= grid[0] - 0.5) & (tt <= grid[-1] + 0.5)
            yi = np.interp(grid, tt[m], s.temps[e.channel][m] - e.Tm, left=np.nan, right=np.nan)
            traces.append(yi)
            ax.plot(grid, yi, color=colors[mat], lw=0.6, alpha=0.35)
        if traces:
            arr = np.vstack(traces)
            mu, sd = np.nanmean(arr, 0), np.nanstd(arr, 0)
            ax.fill_between(grid, mu - sd, mu + sd, color=colors[mat], alpha=0.15, lw=0)
            ax.plot(grid, mu, color=colors[mat], lw=2, label="mean ± SD")
        pred = summary.loc[summary.material == mat, "dT_pred"].iloc[0]
        ax.axhline(pred, color=TEXT, lw=1, ls="--", label=f"theory ΔT = {pred:.2f} °C")
        ax.axvspan(c0, c1, color=NEUTRAL, alpha=0.12, lw=0)
        ax.axvline(0, color="#999999", lw=0.6)
        ax.set_title(f"{MATERIALS[mat]['label']}  (n = {len(traces)})", fontsize=10, color=TEXT)
        ax.set_xlabel("Time from contact onset (s)", color=TEXT, fontsize=9)
        _style(ax)
        ax.legend(fontsize=8, frameon=False, loc="lower right")
    axes[0].set_ylabel("T − Tm (°C)", color=TEXT)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_model_comparison(ev: pd.DataFrame, summary: pd.DataFrame, out: Path):
    mats = list(summary.material)
    labels = [MATERIALS[m]["label"] for m in mats]
    colors = material_colors(mats)
    x = np.arange(len(mats))
    w = 0.36
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))

    ax = axes[0]
    for i, r in summary.iterrows():
        c = colors[r.material]
        ax.bar(i - w / 2 - 0.01, r.dT_mean, w, yerr=r.dT_sd, color=c, capsize=3,
               error_kw=dict(ecolor=TEXT, lw=1))
        ax.bar(i + w / 2 + 0.01, r.dT_pred, w, facecolor="white", edgecolor=c, hatch="///", lw=1.2)
        ax.annotate(f"{r.dT_mean:.2f}", (i - w / 2, r.dT_mean + np.nan_to_num(r.dT_sd)), ha="center", va="bottom",
                    fontsize=8, color=TEXT, xytext=(0, 3), textcoords="offset points")
        ax.annotate(f"{r.dT_pred:.2f}", (i + w / 2, r.dT_pred), ha="center", va="bottom",
                    fontsize=8, color=TEXT, xytext=(0, 3), textcoords="offset points")
    ax.set_xticks(x, labels)
    ax.set_ylabel("Temperature rise ΔT (°C)", color=TEXT)
    ax.set_title("ΔT: measured (solid, mean ± SD) vs theory (hatched)", fontsize=10, color=TEXT)
    _style(ax)

    ax = axes[1]
    for i, r in summary.iterrows():
        c = colors[r.material]
        ax.bar(i - w / 2 - 0.01, r.I_meas_mean, w, yerr=r.I_meas_sd, color=c, capsize=3,
               error_kw=dict(ecolor=TEXT, lw=1))
        ax.bar(i + w / 2 + 0.01, r.I_theory, w, facecolor="white", edgecolor=c, hatch="///", lw=1.2)
        ax.annotate(f"{r.I_meas_mean:.0f}", (i - w / 2, r.I_meas_mean + np.nan_to_num(r.I_meas_sd)), ha="center", va="bottom",
                    fontsize=8, color=TEXT, xytext=(0, 3), textcoords="offset points")
        ax.annotate(f"{r.I_theory:.0f}", (i + w / 2, r.I_theory), ha="center", va="bottom",
                    fontsize=8, color=TEXT, xytext=(0, 3), textcoords="offset points")
    ax.set_xticks(x, [f"#{k} {l}" for k, l in zip(summary.rank_coldest, labels)])
    ax.set_ylim(0, 110)
    ax.set_ylabel("Cold index I (0–100, higher = colder)", color=TEXT)
    ax.set_title("Cold index, ranked coldest → warmest", fontsize=10, color=TEXT)
    _style(ax)

    ax = axes[2]
    for mat in mats:
        g = ev[ev.material == mat]
        ax.scatter(g.dT_pred, g.dT, s=36, color=colors[mat], edgecolor="white", lw=1.5,
                   label=MATERIALS[mat]["label"], zorder=3)
    lim = [min(0, ev.dT.min(), ev.dT_pred.min()) - 0.3, max(ev.dT.max(), ev.dT_pred.max()) * 1.1 + 0.3]
    ax.plot(lim, lim, color=NEUTRAL, lw=1, ls="--", label="y = x")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("Predicted ΔT (°C)", color=TEXT)
    ax.set_ylabel("Measured ΔT (°C)", color=TEXT)
    ax.set_title("Per-trial measured vs predicted", fontsize=10, color=TEXT)
    ax.legend(fontsize=8, frameon=False)
    _style(ax)
    ax.grid(axis="x", color="#e6e6e6", lw=0.8)

    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 7. 報告
# ---------------------------------------------------------------------------
def md_table(df: pd.DataFrame, fmt: dict[str, str] | None = None) -> str:
    fmt = fmt or {}
    head = "| " + " | ".join(df.columns) + " |"
    sep = "|" + "|".join(["---"] * len(df.columns)) + "|"
    lines = [head, sep]
    for _, r in df.iterrows():
        cells = []
        for c in df.columns:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                cells.append("—" if not np.isfinite(v) else format(v, fmt.get(c, ".2f")))
            else:
                cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def write_report(out: Path, ev: pd.DataFrame, summary: pd.DataFrame, tests: list[str], args):
    cols = ["rank_coldest", "material", "n", "dT_mean", "dT_sd", "dT_cv_pct", "dT_pred",
            "dT_rel_err_pct", "I_meas_mean", "I_meas_sd", "I_theory", "e_s_eff_median"]
    flagged = ev[ev["qc_flags"].astype(str) != ""]
    text = f"""# 接觸溫升分析報告

- 產生時間：{time.strftime('%Y-%m-%d %H:%M')}
- 觸摸起點判定：{', '.join(sorted(ev.event_source.unique()))}
- Tm 視窗：接觸前 {args.baseline_window[0]:g}–{args.baseline_window[1]:g} s；Tc 視窗：接觸後 {args.contact_window[0]:g}–{args.contact_window[1]:g} s
- 皮膚熱滲透率 e_s = {args.e_skin:g} W·s^0.5·m^-2·K^-1；未量到手指溫度時 Ts = {args.ts:g} °C

## 重複性與理論比較（依冷感指數排序，1 = 最冷）

{md_table(summary[cols], dict(n="d", rank_coldest="d", dT_cv_pct=".1f", dT_rel_err_pct=".1f",
                                    I_meas_mean=".1f", I_meas_sd=".1f", I_theory=".1f", e_s_eff_median=".0f"))}

- ΔT_pred = e_s/(e_s+e_m)·(Ts−Tm)；I = 100·[1 − ΔT/(Ts−Tm)]，理論 I = 100·e_m/(e_s+e_m)
- e_s_eff：由實測 ΔT 反推的等效皮膚熱滲透率（= e_m·r/(1−r)，r = ΔT/(Ts−Tm)）。
  若各材質反推值差很多，代表模型假設（半無限體、理想接觸、NTC 即時響應）在該材質偏離較大。

## 統計檢定

""" + "\n".join(f"- {s}" for s in tests) + f"""

## 品質旗標（{len(flagged)} / {len(ev)} 次接觸）

- baseline_drift：接觸前基線斜率 > {args.max_baseline_slope} °C/s（上一次觸摸的熱還沒散，建議延長間隔）
- not_equilibrated：材質溫度與環境 NTC 相差 > 1 °C
- small_Ts-Tm：手指與材質溫差 ≤ 2 °C，指數不穩定
- released_before_window：手指在 Tc 視窗結束前就放開（FSR 判定）

圖表：timeseries_*.png、aligned_curves.png、model_comparison.png；逐次資料：events.csv
"""
    (out / "report.md").write_text(text, encoding="utf-8")


# ---------------------------------------------------------------------------
# 指令：analyze
# ---------------------------------------------------------------------------
def cmd_analyze(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sessions, all_ev = {}, []
    for f in args.files:
        p = Path(f)
        print(f"讀取 {p}")
        sess = load_session(p, args)
        if sess.name in sessions:  # 檔名重複時加序號
            sess.name = f"{sess.name}_{len(sessions)}"
        sessions[sess.name] = sess
        # 靜置檢查：開頭 10 s 各通道是否一致
        eq = {ch: window_mean(sess.t, y, 0, 10) for ch, y in sess.temps.items()}
        print("  開頭 10 s 平均溫度：" + ", ".join(f"{k}={v:.2f}" for k, v in eq.items()))
        ev, finger_events = extract_events(sess, args)
        if finger_events:
            print("  手指溫度 Ts：" + ", ".join(f"{ts:.2f}°C@{tf:.0f}s" for tf, ts in finger_events))
        print(f"  擷取到 {len(ev)} 次材質接觸")
        if not ev.empty:
            plot_timeseries(sess, ev, finger_events, args, out / f"timeseries_{sess.name}.png")
            all_ev.append(ev)

    if not all_ev:
        raise SystemExit("沒有擷取到任何接觸事件。請檢查欄名、--input 種類，"
                         "或調低 --slope-threshold / --min-rise。")
    ev = pd.concat(all_ev, ignore_index=True)
    if args.drop_flagged:
        n0 = len(ev)
        ev = ev[ev["qc_flags"].astype(str) == ""].reset_index(drop=True)
        print(f"排除有品質旗標的接觸：{n0 - len(ev)} 次")
    ev.to_csv(out / "events.csv", index=False, float_format="%.4f")

    summary = summarize(ev, args.e_skin)
    summary.to_csv(out / "summary.csv", index=False, float_format="%.4f")
    tests = group_tests(ev)
    plot_aligned(sessions, ev, summary, args, out / "aligned_curves.png")
    plot_model_comparison(ev, summary, out / "model_comparison.png")
    write_report(out, ev, summary, tests, args)

    pd.set_option("display.width", 160)
    print("\n=== 各材質摘要（rank 1 = 最冷）===")
    print(summary[["rank_coldest", "material", "n", "dT_mean", "dT_sd", "dT_pred",
                   "I_meas_mean", "I_theory"]].round(2).to_string(index=False))
    print("\n" + "\n".join(tests))
    print(f"\n輸出資料夾：{out.resolve()}")


# ---------------------------------------------------------------------------
# 指令：calibrate
# ---------------------------------------------------------------------------
NON_NTC_COLS = {"ref_c", "_grp", "_file", "fsr", "t_ms", "time_ms", "millis", "ms",
                "t_s", "time_s", "t", "time", "pc_time_s"}


def load_calibration_files(specs: list[str], args) -> pd.DataFrame:
    """讀校正資料。
    - 「檔案:溫度」：record 直接錄下的檔案，整個檔案都在同一個水浴，溫度 = 標準溫度計讀數
    - 「檔案:mean」：沒有溫度計時用。參考溫度 = 同一水浴中所有 NTC（規格 B 值換算）的平均，
                     校正結果是讓每顆 NTC 和平均值對齊（相對校正）
    - 單一檔案（沒有 :溫度）：檔案內要有 ref_C 欄
    每個水浴檔會檢查讀值是否穩定（SD 與漂移）。"""
    circuit = Circuit(vcc=args.vcc, r_fixed=args.r_fixed, ntc_low=not args.ntc_high)
    nominal = NTCModel(B=args.beta, R0=args.r0)
    skip = NON_NTC_COLS | {args.fsr.lower()}
    frames = []
    for spec in specs:
        path, ref = spec, None
        if ":" in spec:
            head, tail = spec.rsplit(":", 1)
            if tail.strip().lower() == "mean":
                path, ref = head, "mean"
            else:
                try:
                    path, ref = head, float(tail)
                except ValueError:
                    pass
        df = pd.read_csv(path, comment="#")
        df.columns = [str(c).strip() for c in df.columns]
        ntc = [c for c in df.columns if c.lower() not in skip]
        if ref == "mean":
            temps = np.column_stack([
                nominal.r_to_celsius(circuit.to_resistance(df[c].to_numpy(float), args.input)) for c in ntc])
            df["ref_C"] = np.nanmean(temps, axis=1)
            spread = np.nanmean(temps, axis=0) - np.nanmean(temps)
            print(f"  {Path(path).name}：平均 {np.nanmean(temps):.2f} °C（規格 B 值換算），各顆與平均差 "
                  + ", ".join(f"{c} {d:+.2f}" for c, d in zip(ntc, spread)))
            df["_grp"] = Path(path).name
        elif ref is not None:
            df["ref_C"] = ref
            df["_grp"] = Path(path).name
        else:
            col = _find_col(df, args.ref_col)
            if col is None:
                raise SystemExit(f"{path} 沒有參考溫度欄 '{args.ref_col}'；"
                                 f"如果是 record 錄的檔案，請寫成 {path}:<溫度計讀數> 或 {path}:mean")
            df = df.rename(columns={col: "ref_C"})
            # 同一個參考溫度的多筆讀值先平均，參考溫度四捨五入到 0.5 °C 分組
            df["_grp"] = Path(path).name + "@" + ((df["ref_C"] * 2).round() / 2).astype(str)
        df["_file"] = Path(path).name
        frames.append(df)
        if ref is not None:  # 穩定度檢查：前後半段平均差（漂移）、整體 SD
            num = df.select_dtypes("number").drop(columns=["ref_C"], errors="ignore")
            num = num[[c for c in num.columns if c in ntc]]
            half = len(num) // 2
            drift = (num.iloc[half:].mean() - num.iloc[:half].mean()).abs()
            label = "mean" if ref == "mean" else f"{ref:g} °C"
            print(f"  {Path(path).name}（{label}，{len(df)} 筆）："
                  + ", ".join(f"{c} SD={num[c].std():.5f} 漂移={drift[c]:.5f}" for c in num.columns))
    return pd.concat(frames, ignore_index=True)


def cmd_calibrate(args):
    """
    校正檔格式：每列一次讀值
        ref_C,Al,Wood,Steel,Finger
        0.12,3.812,3.805,...      ← 冰水，標準溫度計讀 0.12 °C
        ...
        24.9,2.501,...            ← 室溫水
        ...
        44.8,1.402,...            ← 溫水
    NTC 欄的數值種類同 --input（voltage / ads1115 / uno / resistance）。
    """
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df = load_calibration_files(args.files, args)
    ref_col = "ref_C"
    circuit = Circuit(vcc=args.vcc, r_fixed=args.r_fixed, ntc_low=not args.ntc_high)
    nominal = NTCModel(B=args.beta, R0=args.r0)

    skip = NON_NTC_COLS | {args.fsr.lower()}
    ch_cols = [c for c in df.columns if c.lower() not in skip]
    print(f"NTC 通道：{ch_cols}")
    result, rows = {"vcc": args.vcc, "r_fixed": args.r_fixed, "input": args.input, "channels": {}}, []
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, ch in enumerate(ch_cols):
        r = circuit.to_resistance(pd.to_numeric(df[ch], errors="coerce").to_numpy(float), args.input)
        g = pd.DataFrame({"T": df[ref_col], "R": r, "grp": df["_grp"]}).dropna().groupby("grp").mean()
        if len(g) < 1:
            print(f"  {ch}: 沒有有效讀值，略過")
            continue
        T_k, lnR = g["T"].to_numpy() + KELVIN, np.log(g["R"].to_numpy())

        if len(g) == 1:
            # 只有 1 個點：B 用規格值，只修正 R25（= 偏移校正）
            B = args.beta
            R0 = float(math.exp(lnR[0] - B * (1.0 / T_k[0] - 1.0 / (25.0 + KELVIN))))
        else:
            # B 參數式：1/T = a + b·lnR → B = 1/b，R0 = R(25 °C)
            b, a = np.polyfit(lnR, 1.0 / T_k, 1)
            B = 1.0 / b
            R0 = math.exp((1.0 / (25.0 + KELVIN) - a) / b)
        beta = NTCModel("beta", B=B, R0=R0)
        entry = {"beta": dict(B=B, R0=R0, T0_C=25.0), "sh": None,
                 "points": [dict(ref_C=float(tc), R_ohm=float(rr)) for tc, rr in zip(g["T"], g["R"])]}

        sh = None
        if len(g) >= 3:  # Steinhart–Hart（3 點剛好解出，>3 點最小平方）
            A = np.column_stack([np.ones_like(lnR), lnR, lnR ** 3])
            coef, *_ = np.linalg.lstsq(A, 1.0 / T_k, rcond=None)
            sh = NTCModel("sh", a1=coef[0], a2=coef[1], a3=coef[2])
            entry["sh"] = dict(a1=float(coef[0]), a2=float(coef[1]), a3=float(coef[2]))
        result["channels"][ch] = entry

        for (tref, rr) in zip(g["T"], g["R"]):
            rows.append(dict(
                channel=ch, ref_C=tref, R_ohm=rr,
                nominal_C=float(nominal.r_to_celsius(rr)),
                nominal_err=float(nominal.r_to_celsius(rr)) - tref,
                beta_err=float(beta.r_to_celsius(rr)) - tref,
                sh_err=(float(sh.r_to_celsius(rr)) - tref) if sh else np.nan,
            ))
        print(f"  {ch}: B = {B:.0f} K, R25 = {R0:.0f} Ω")
        col = SERIES_COLORS[i % len(SERIES_COLORS)]
        tt = np.linspace(g["T"].min() - 3, g["T"].max() + 3, 100)
        ax.plot(tt, beta.celsius_to_r(tt) / 1000, color=col, lw=1.5, label=f"{ch} (B={B:.0f})")
        ax.scatter(g["T"], g["R"] / 1000, color=col, s=40, edgecolor="white", lw=1.5, zorder=3)
    tt = np.linspace(-2, 50, 100)
    ax.plot(tt, nominal.celsius_to_r(tt) / 1000, color=NEUTRAL, lw=1, ls="--",
            label=f"nominal (B={args.beta:g})")
    ax.set_xlabel("Reference temperature (°C)", color=TEXT)
    ax.set_ylabel("NTC resistance (kΩ)", color=TEXT)
    ax.set_yscale("log")
    ax.legend(fontsize=8, frameon=False)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out / "calibration_curves.png", dpi=150)
    plt.close(fig)

    table = pd.DataFrame(rows)
    table.to_csv(out / "calibration_table.csv", index=False, float_format="%.4f")
    (out / "calibration.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n=== 各校正點偏差（°C；nominal = 規格 B 值，beta = 擬合 B 參數式，sh = Steinhart–Hart）===")
    print(table.round(3).to_string(index=False))
    print("\n註：3 點校正時 Steinhart–Hart 會剛好通過 3 點（偏差 ≈ 0，無法自我驗證），"
          "B 參數式的殘差才是模型誤差的估計；建議另量第 4 點做驗證。")
    print(f"\n已輸出 {out / 'calibration.json'}（analyze 時用 --cal 指定）")


# ---------------------------------------------------------------------------
# 指令：subjective
# ---------------------------------------------------------------------------
def kendall_tau(order_a: list[str], order_b: list[str]) -> float:
    items = [x for x in order_a if x in order_b]
    pa = {x: i for i, x in enumerate(order_a)}
    pb = {x: i for i, x in enumerate(order_b)}
    conc = disc = 0
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            s = np.sign(pa[items[i]] - pa[items[j]]) * np.sign(pb[items[i]] - pb[items[j]])
            conc += s > 0
            disc += s < 0
    n = conc + disc
    return (conc - disc) / n if n else np.nan


def cmd_subjective(args):
    """
    主觀排序檔格式（每位受測者一列，由最冷排到最暖，材質名稱用 aluminum/wood/stainless 或欄名 Al/Wood/Steel）：
        subject,coldest,2nd,3rd
        S1,Al,Steel,Wood
        S2,Steel,Al,Wood
    """
    df = pd.read_csv(args.file, comment="#")
    alias = {k.lower(): v for k, v in parse_material_map(args.materials).items()}
    alias.update({m: m for m in MATERIALS})
    alias.update({v["label"].lower(): m for m, v in MATERIALS.items()})

    if args.summary:
        s = pd.read_csv(args.summary).sort_values("rank_coldest")
        instrument = list(s.material)
        src = f"儀器實測（{args.summary}）"
    else:
        mats = list(dict.fromkeys(parse_material_map(args.materials).values()))
        instrument = sorted(mats, key=lambda m: -cold_index_theory(effusivity(m), args.e_skin))
        src = "理論冷感指數"
    print(f"參考排序（{src}）：{' > '.join(instrument)}（左邊最冷）")

    rows, pair_hits = [], {}
    for _, r in df.iterrows():
        subj = r.iloc[0]
        order = [alias.get(str(v).strip().lower()) for v in r.iloc[1:] if pd.notna(v)]
        order = [o for o in order if o]
        tau = kendall_tau(instrument, order)
        common = [m for m in instrument if m in order]
        n_pairs = agree = 0
        for i in range(len(common)):
            for j in range(i + 1, len(common)):
                a, b = common[i], common[j]  # 儀器認為 a 比 b 冷
                ok = order.index(a) < order.index(b)
                agree += ok
                n_pairs += 1
                pair_hits.setdefault(f"{a} colder than {b}", []).append(ok)
        rows.append(dict(subject=subj, order=" > ".join(order),
                         exact_match=order[:len(common)] == common,
                         pair_agree=agree / n_pairs if n_pairs else np.nan, kendall_tau=tau))
    res = pd.DataFrame(rows)
    print(res.to_string(index=False))
    print(f"\n完全一致比例：{res.exact_match.mean() * 100:.0f}%（{res.exact_match.sum()}/{len(res)}）")
    print(f"成對比較一致率：{res.pair_agree.mean() * 100:.0f}%；平均 Kendall τ = {res.kendall_tau.mean():.2f}")
    for k, v in pair_hits.items():
        n, hit = len(v), sum(v)
        line = f"  {k}：{hit}/{n} 人同意"
        if sps is not None and n > 0:
            p = sps.binomtest(hit, n, 0.5, alternative="greater").pvalue
            line += f"（單尾二項檢定 vs 猜測 50%：p = {p:.3g}）"
        print(line)
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(args.out, index=False)
        print(f"已輸出 {args.out}")


# ---------------------------------------------------------------------------
# 指令：record（序列埠記錄）
# ---------------------------------------------------------------------------
def cmd_record(args):
    """搭配 thermal_touch_logger.ino。開啟序列埠 → 送 'V'（電壓模式＋欄名） → 逐列寫入 CSV（前面加電腦時間 pc_time_s）。"""
    try:
        import serial
    except ImportError:
        raise SystemExit("需要 pyserial：pip install pyserial")
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    try:
        ser = serial.Serial(args.port, args.baud, timeout=0.5)
    except serial.SerialException as e:
        raise SystemExit(f"無法開啟 {args.port}：{e}\n"
                         "（確認 USB 已接上、序列埠名稱正確、Arduino IDE 的序列埠監控視窗已關閉）")
    time.sleep(2.0)  # Uno 開啟序列埠會重置，等 bootloader 跑完
    ser.reset_input_buffer()
    ser.write(b"V")  # 切到分析模式（電壓輸出），Arduino 會回送欄名列

    def read_line():
        return ser.readline().decode("utf-8", errors="ignore").strip()

    def is_numeric(parts):
        try:
            [float(x) for x in parts]
            return True
        except ValueError:
            return False

    # 等欄名列（最多 3 秒）；期間的數據列先丟掉
    header = args.columns.split(",") if args.columns else None
    deadline = time.time() + 3.0
    while header is None and time.time() < deadline:
        line = read_line()
        if not line:
            continue
        if line.startswith("#"):
            print(f"  Arduino：{line}")
            continue
        parts = [x.strip() for x in line.split(",")]
        if not is_numeric(parts) and all(parts):
            header = parts
    if header is None:
        header = DEFAULT_RECORD_COLUMNS.split(",")
        print(f"  [提醒] 沒收到欄名列，使用預設欄名 {DEFAULT_RECORD_COLUMNS}")
    print(f"欄名：{','.join(header)}")
    print(f"記錄中 → {out}" + (f"（{args.duration:g} 秒）" if args.duration > 0 else "（Ctrl+C 結束）"))

    t_start, n, bad = time.time(), 0, 0
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(",".join(["pc_time_s"] + header) + "\n")
        try:
            while args.duration <= 0 or time.time() - t_start < args.duration:
                line = read_line()
                if not line:
                    continue
                if line.startswith("#"):
                    print(f"\n  Arduino：{line}")
                    continue
                parts = [x.strip() for x in line.split(",")]
                if len(parts) != len(header) or not is_numeric(parts):
                    bad += 1  # 欄名列或斷掉的半列
                    continue
                fh.write(f"{time.time() - t_start:.3f}," + ",".join(parts) + "\n")
                n += 1
                if n % 10 == 0:
                    fh.flush()
                    print(f"\r  {n} 筆  最新：{line[:72]}   ", end="", flush=True)
        except KeyboardInterrupt:
            pass
    ser.close()
    print(f"\n完成，共 {n} 筆" + (f"（略過 {bad} 列格式不符）" if bad else ""))
    if n == 0:
        print("沒有收到任何數據：檢查鮑率是否為 115200、Arduino 是否已上傳 thermal_touch_logger.ino")


# ---------------------------------------------------------------------------
# 指令：watch（另開一個終端機，即時看正在錄的檔案是否穩定）
# ---------------------------------------------------------------------------
def cmd_watch(args):
    circuit = Circuit(vcc=args.vcc, r_fixed=args.r_fixed, ntc_low=not args.ntc_high)
    cal = load_calibration(args.cal, "beta")
    nominal = NTCModel(B=args.beta, R0=args.r0)
    mats = list(parse_material_map(args.materials))
    print(f"監看 {args.file}（每 {args.every:g} 秒更新，Ctrl+C 結束）")
    print(f"括號內 = 最近 {args.window:g} 秒的變化速度 °C/min；"
          f"穩定條件：材質通道 |變化| < {args.max_slope} °C/min 且材質之間相差 < {args.max_spread} °C")
    try:
        while True:
            try:
                df = pd.read_csv(args.file, on_bad_lines="skip").dropna()
            except (FileNotFoundError, pd.errors.EmptyDataError):
                time.sleep(args.every)
                continue
            if len(df) < 20:
                time.sleep(args.every)
                continue
            t = _time_seconds(df, 10.0)
            w = t >= t[-1] - args.window
            parts, slopes, now = [], {}, {}
            for col in df.columns:
                if col in ("pc_time_s", "t_ms") or col.lower() == "fsr":
                    continue
                x = pd.to_numeric(df[col], errors="coerce").to_numpy(float)
                T = x if args.input == "celsius" else \
                    cal.get(col, nominal).r_to_celsius(circuit.to_resistance(x, args.input))
                now[col] = float(np.nanmean(T[-10:]))
                slopes[col] = float(np.polyfit(t[w], T[w], 1)[0] * 60) if w.sum() > 10 else np.nan
                parts.append(f"{col} {now[col]:.2f}({slopes[col]:+.2f})")
            mvals = [now[c] for c in mats if c in now]
            spread = max(mvals) - min(mvals) if mvals else np.nan
            stable = all(abs(slopes[c]) < args.max_slope for c in mats if c in slopes) and spread < args.max_spread
            fsr = f" FSR {df[_find_col(df, 'FSR')].iloc[-1]:.0f}" if _find_col(df, "FSR") else ""
            status = "✓ 穩定，可以開始觸摸" if stable else "… 尚未穩定"
            print(f"[{t[-1]:6.0f}s] " + "  ".join(parts) + f" | 材質相差 {spread:.2f}{fsr} | {status}", flush=True)
            time.sleep(args.every)
    except KeyboardInterrupt:
        pass


# ---------------------------------------------------------------------------
# 指令：simulate（產生模擬資料）
# ---------------------------------------------------------------------------
def cmd_simulate(args):
    rng = np.random.default_rng(args.seed)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    fs = 10.0
    circuit = Circuit()
    mat_map = parse_material_map(DEFAULT_MATERIAL_MAP)
    cols = list(mat_map)
    true_ntc = {c: NTCModel(B=3950 + rng.normal(0, 25), R0=10_000 * (1 + rng.normal(0, 0.01)))
                for c in cols + [DEFAULT_FINGER_COL]}

    # 時間表：每輪 = 手指 20 s → 依隨機順序按每片材質 10 s，間隔 30 s
    schedule, t = [], 15.0
    for _ in range(args.reps):
        ts = rng.normal(33.0, 0.8)
        schedule.append(("finger", t, 20.0, ts))
        t += 30.0
        for c in rng.permutation(cols):
            schedule.append((c, t, 10.0, ts))
            t += 10.0 + 30.0
    T_end = t + 10.0
    tt = np.arange(0, T_end, 1 / fs)
    amb = 24.0 + 0.3 * np.sin(2 * np.pi * tt / 1800) + 0.05 * tt / T_end

    def first_order(target, tau):
        y = np.empty_like(target)
        y[0] = target[0]
        a = 1 / (tau * fs)
        for i in range(1, len(target)):
            y[i] = y[i - 1] + a * (target[i] - y[i - 1])
        return y

    temps, fsr = {}, rng.normal(4, 1.5, len(tt)).clip(0)
    # 回溫時間常數：鋁熱擴散快、木頭慢（會留下上一次觸摸的熱）
    recover_tau = {"aluminum": 3.0, "wood": 25.0, "acrylic": 18.0, "stainless": 6.0}
    for c in cols:
        mat = mat_map[c]
        rise = np.zeros_like(tt)
        tau_series = np.full_like(tt, recover_tau[mat])
        for who, t0, dur, ts in schedule:
            if who != c:
                continue
            m = (tt >= t0) & (tt < t0 + dur)
            gain = rng.uniform(0.75, 1.0)  # 按壓力/接觸面積造成的差異
            rise[m] = gain * float(predict_dT(effusivity(mat), ts, 24.0))
            tau_series[m] = 1.2  # NTC 珠 + 膠帶的響應時間常數
            fsr[m] = rng.normal(500 * gain, 30, m.sum())
        y = np.empty_like(tt)
        y[0] = amb[0]
        for i in range(1, len(tt)):
            target = amb[i] + rise[i]
            y[i] = y[i - 1] + (target - y[i - 1]) / (tau_series[i] * fs)
        temps[c] = y
    target = amb.copy()
    for who, t0, dur, ts in schedule:
        if who == "finger":
            target[(tt >= t0) & (tt < t0 + dur)] = ts - 0.6  # 量到的略低於皮膚溫
    temps[DEFAULT_FINGER_COL] = first_order(target, 5.0)

    df = pd.DataFrame({"t_ms": (tt * 1000).round().astype(int)})
    for c, y in temps.items():
        y = y + rng.normal(0, 0.01, len(y))
        v = circuit.resistance_to_voltage(true_ntc[c].celsius_to_r(y))
        df[c] = np.round(v / 0.000125) * 0.000125  # ADS1115 量化 0.125 mV
    df[DEFAULT_FSR_COL] = fsr.round().astype(int)
    df.to_csv(out / "session.csv", index=False, float_format="%.5f")

    # 校正資料：冰水 / 室溫水 / 溫水，各 20 筆
    rows = []
    for ref in (0.2, 24.8, 45.1):
        for _ in range(20):
            r = {"ref_C": round(ref + rng.normal(0, 0.03), 2)}
            for c in cols + [DEFAULT_FINGER_COL]:
                v = circuit.resistance_to_voltage(true_ntc[c].celsius_to_r(ref + rng.normal(0, 0.02)))
                r[c] = round(float(v), 5)
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / "calibration.csv", index=False)

    # 主觀排序：木頭幾乎都被排最暖；鋁與不鏽鋼都很冰，較難分
    subj = []
    for i in range(8):
        order = ["Al", "Steel", "Wood"] if rng.random() < 0.7 else ["Steel", "Al", "Wood"]
        subj.append([f"S{i + 1}"] + order)
    pd.DataFrame(subj, columns=["subject", "coldest", "2nd", "3rd"]).to_csv(out / "subjective.csv", index=False)
    print(f"已產生模擬資料於 {out.resolve()}：session.csv、calibration.csv、subjective.csv")
    print("（模擬資料只用來測試程式，請勿放進報告）")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def add_common(p):
    g = p.add_argument_group("電路與換算")
    g.add_argument("--input", default="voltage",
                   choices=["voltage", "mv", "ads1115", "uno", "resistance", "celsius"],
                   help="NTC 欄位的數值種類（預設 voltage）")
    g.add_argument("--vcc", type=float, default=5.0, help="分壓電路供電電壓（建議實測）")
    g.add_argument("--r-fixed", type=float, default=10_000.0, help="分壓固定電阻 Ω")
    g.add_argument("--ntc-high", action="store_true", help="NTC 接在 +5V 側（預設接 GND 側）")
    g.add_argument("--beta", type=float, default=3950.0, help="未校正時使用的 B 值")
    g.add_argument("--r0", type=float, default=10_000.0, help="未校正時使用的 R25")
    g.add_argument("--materials", default=DEFAULT_MATERIAL_MAP,
                   help=f"欄名:材質 對應（預設 {DEFAULT_MATERIAL_MAP}）")
    g.add_argument("--e-skin", type=float, default=E_SKIN_DEFAULT, help="皮膚熱滲透率")


def build_parser():
    ap = argparse.ArgumentParser(description="NTC 接觸溫升 / 冷感指數 分析",
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("analyze", help="擷取接觸事件、計算 ΔT 與冷感指數、比較理論",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("files", nargs="+", help="一或多個 session CSV")
    p.add_argument("--out", default="results")
    add_common(p)
    p.add_argument("--cal", help="calibrate 產生的 calibration.json")
    p.add_argument("--cal-model", default="beta", choices=["beta", "sh"])
    p.add_argument("--fs", type=float, default=10.0, help="沒有時間欄時的取樣率 Hz")
    p.add_argument("--finger", default=DEFAULT_FINGER_COL)
    p.add_argument("--ambient", default=DEFAULT_AMBIENT_COL)
    p.add_argument("--fsr", default=DEFAULT_FSR_COL)
    p.add_argument("--ts", type=float, default=33.0, help="沒有手指 NTC 時的 Ts")
    p.add_argument("--finger-hold", type=float, default=25.0, help="手指平台溫度搜尋長度 s")
    p.add_argument("--event-source", default="auto", choices=["auto", "fsr", "temperature"])
    p.add_argument("--fsr-threshold", type=float, default=None, help="FSR 門檻（預設自動）")
    p.add_argument("--slope-threshold", type=float, default=0.05, help="觸摸起點斜率門檻 °C/s")
    p.add_argument("--min-rise", type=float, default=0.1, help="起點後 4 s 內最少升溫 °C")
    p.add_argument("--refractory", type=float, default=12.0, help="同一通道兩次觸摸最短間隔 s")
    p.add_argument("--baseline-window", type=float, nargs=2, default=[3.0, 0.5],
                   metavar=("FROM", "TO"), help="Tm：接觸前 FROM~TO 秒")
    p.add_argument("--contact-window", type=float, nargs=2, default=[3.0, 6.0],
                   metavar=("FROM", "TO"), help="Tc：接觸後 FROM~TO 秒")
    p.add_argument("--max-baseline-slope", type=float, default=0.03)
    p.add_argument("--drop-flagged", action="store_true", help="排除有品質旗標的接觸")
    p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("calibrate", help="三點校正每顆 NTC",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("files", nargs="+",
                   help="一個含 ref_C 欄的檔案，或多個「檔案:參考溫度」，例如 cal_ice.csv:0.2 cal_room.csv:24.8")
    p.add_argument("--out", default="calibration")
    p.add_argument("--ref-col", default="ref_C")
    p.add_argument("--fsr", default=DEFAULT_FSR_COL, help="非 NTC 欄位（會略過）")
    add_common(p)
    p.set_defaults(func=cmd_calibrate)

    p = sub.add_parser("subjective", help="受測者冷暖排序 vs 儀器排序",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("file")
    p.add_argument("--summary", help="analyze 輸出的 summary.csv（省略則用理論排序）")
    p.add_argument("--materials", default=DEFAULT_MATERIAL_MAP)
    p.add_argument("--e-skin", type=float, default=E_SKIN_DEFAULT)
    p.add_argument("--out", help="輸出 CSV")
    p.set_defaults(func=cmd_subjective)

    p = sub.add_parser("record", help="從 Arduino 序列埠記錄 CSV",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--port", required=True, help="例如 /dev/cu.usbmodem14101")
    p.add_argument("--baud", type=int, default=115200)
    p.add_argument("--out", default="data/session.csv")
    p.add_argument("--columns", help="Arduino 沒送欄名時手動指定，例如 t_ms,Al,Wood,Steel,Finger,FSR")
    p.add_argument("--duration", type=float, default=0, help="秒，0 = 直到 Ctrl+C")
    p.set_defaults(func=cmd_record)

    p = sub.add_parser("watch", help="即時監看正在錄的檔案是否穩定（另開終端機執行）",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("file")
    add_common(p)
    p.add_argument("--cal", help="calibration.json")
    p.add_argument("--every", type=float, default=5.0, help="更新間隔 s")
    p.add_argument("--window", type=float, default=60.0, help="計算變化速度的時間長度 s")
    p.add_argument("--max-slope", type=float, default=0.05, help="穩定門檻 °C/min")
    p.add_argument("--max-spread", type=float, default=1.0, help="材質之間最大差異 °C（ΔT 用各片自己的基線，不需完全相同）")
    p.set_defaults(func=cmd_watch)

    p = sub.add_parser("simulate", help="產生模擬資料測試流程",
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--out", default="demo")
    p.add_argument("--reps", type=int, default=10)
    p.add_argument("--seed", type=int, default=7)
    p.set_defaults(func=cmd_simulate)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
