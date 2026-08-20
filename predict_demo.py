#!/usr/bin/env python3
"""
現場預測示演：2026-08-14 上午 9:30 MYT, Johor 測站.
演示 Cerapan Matahari 的 PREDICT 功能，並把結果寫入 PDF.
"""
import sys
import os

# == 關鍵：清除有衝突的 PYTHONPATH 環境變量，避免載入損壞的 PIL ==
if 'PYTHONPATH' in os.environ:
    del os.environ['PYTHONPATH']

# 同時從 sys.path 中移除 hermes-agent 及其 venv 的 site-packages
bad_paths = [
    '/Users/elvinkoojunkiet/.hermes/hermes-agent',
    '/Users/elvinkoojunkiet/.hermes/hermes-agent/venv/lib/python3.11/site-packages',
]
sys.path = [p for p in sys.path if p not in bad_paths]

# 插入正確的全域 site-packages（PIL 和 reportlab 位於此）
global_sp = "/Library/Developer/CommandLineTools/Library/Frameworks/Python3.framework/Versions/3.9/lib/python3.9/site-packages"
if global_sp not in sys.path:
    sys.path.insert(0, global_sp)

sys.path.insert(0, '/Users/elvinkoojunkiet/Downloads/solarsurvey')

# 調試信息：確認 Python 環境
print(f"DEBUG: Python 可執行文件: {sys.executable}")
print(f"DEBUG: Python 版本: {sys.version}")
print(f"DEBUG: 清理後 sys.path 前幾項: {sys.path[:5]}")

# 確認能否導入 PIL 和 reportlab
try:
    import PIL.Image
    print(f"DEBUG: PIL 版本: {PIL.Image.__version__ if hasattr(PIL.Image, '__version__') else 'unknown'}")
except Exception as e:
    print(f"DEBUG: PIL 導入失敗: {e}")
    sys.exit(1)

try:
    import reportlab
    print(f"DEBUG: reportlab 版本: {reportlab.Version}")
except Exception as e:
    print(f"DEBUG: reportlab 導入失敗: {e}")
    sys.exit(1)

import math
from cerapan_complete import (
    predict, state_epsg, dms, parse_dmmss, apparent_altitude,
    solar_position, cassini_inverse, grid_convergence, STATE_ORIGINS,
)
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

# 場景設定
state = 'JOHOR'
station_e = 120000.0   # 示例 eastering (m)
station_n = 60000.0    # 示例 northing (m)
date = '2026-08-14'
start_local = '9.3000'
backsight_bearing = '45.0000'
circle_on_backsight = '45.0000'

# 測站位置
lat, lon = cassini_inverse(station_e, station_n, *STATE_ORIGINS[state])
gamma = grid_convergence(station_e, lat)
epsg, state_name = state_epsg(STATE_ORIGINS[state][0]) or ('GDM2000/Johor', state)

# 預測序列
seq = predict(
    station_e, station_n, state,
    date, start_local,
    backsight_bearing=backsight_bearing,
    circle_on_backsight=circle_on_backsight,
    interval_min=1.0,
    pressure=1010.0,
    temperature=30.0,
)

# ---- 打印到控制台 ----
print('=' * 72)
print('  Cerapan Matahari — 現場預測示演')
print('=' * 72)
print(f'  測站: {state_name}  ({epsg})')
print(f'  格網座標: E {station_e:.3f} m, N {station_n:.3f} m')
print(f'  地理座標: 緯度 {lat:.6f}°, 經度 {lon:.6f}°')
print(f'  格網收斂 (tirusan): {dms(-gamma)}')
print()
print(f'  預測日期: {date}  上午 9:30 (馬來西亞時間)')
print(f'  backsight grid bearing: {backsight_bearing}')
print()
print(f'  {"TIME":<8} {"FACE":<5} {"LIMB":<5} {"HORIZONTAL (d.mmss)":<20} {"VERTICAL (d.mmss)":<18} {"AZIMUTH":<10} {"ALT (app)":<10}')
print(f'  {"────":<8} {"────":<5} {"────":<5} {"─────────────────────":<20} {"─────────────────":<18} {"───────":<10} {"────────":<10}')
for p in seq:
    print('  ' + f'{p["time"]:<7} {p["face"]:<5} {p["limb"]:<5} {p["horizontal"]:<20.4f} {p["vertical"]:<18.4f} {dms(p["azimuth"]):<9} {dms(p["altitude"]):<10}')
print()
print('─ 註解:')
print('   • FL = Face Left (P.Kiri),  FR = Face Right (P.Kanan)')
print('   • O+ = 右切線 (右太陽緣),  +O = 左切線 (左太陽緣)')
print('   • Vertical 讀數是天頂距 (zenith distance) 表示 (90° − 高度)')
print('   • FR 水平讀數 = H + 180°；FR 天頂距 = 360° − 垂直讀數')
print('   • 這個預測用於提醒你在野外時應該對準太陽緣的大致位置')
print('   • 實際讀數應與你的 GPS 時間同步: 太陽每秒移動約 14″')
print('=' * 72)

# ---- 寫 PDF ----
pdf_path = '/Users/elvinkoojunkiet/Desktop/cerapan_predict_2026-08-14.pdf'
header = ['TIME', 'FACE', 'LIMB', 'HORIZONTAL (d.mmss)', 'VERTICAL (d.mmss)', 'AZIMUTH', 'ALT (app)']
rows = [
    [p['time'], p['face'], p['limb'],
     f'{p["horizontal"]:.4f}', f'{p["vertical"]:.4f}',
     dms(p['azimuth']), dms(p['altitude'])]
    for p in seq
]
notes = [
    '註解:',
    '• FL = Face Left (P.Kiri),  FR = Face Right (P.Kanan)',
    '• O+ = 右切線 (右太陽緣),  +O = 左切線 (左太陽緣)',
    '• Vertical 讀數是天頂距 (zenith distance) 表示 (90° − 高度)',
    '• FR 水平讀數 = H + 180°；FR 天頂距 = 360° − 垂直讀數',
    '• 這個預測用於提醒你在野外時應該對準太陽緣的大致位置',
    '• 實際讀數應與你的 GPS 時間同步: 太陽每秒移動約 14″',
    '',
    '預測基於 NOAA 演算法 + JUPEM 氣象修正 (Biasan & Bezalihat),',
    '誤差範圍: 方位 ~35″ (最壞情況), 高度 ~25″.',
]

c = canvas.Canvas(pdf_path, pagesize=A4)
w, h = A4
y = h - 25*mm

c.setFont('Helvetica-Bold', 16)
c.drawString(20*mm, y, 'Cerapan Matahari — 預測報告')
y -= 8*mm
c.setFont('Helvetica', 11)
c.drawString(20*mm, y, f'日期: {date}  上午 9:30 (馬來西亞時間)')
y -= 5*mm
c.drawString(20*mm, y, f'測站所在地: {state_name}  ({epsg})')
y -= 5*mm
c.drawString(20*mm, y, f'測站座標: E {station_e:.3f} m, N {station_n:.3f} m')
y -= 5*mm
c.drawString(20*mm, y, f'地理座標: 緯度 {lat:.6f}°, 經度 {lon:.6f}°')
y -= 5*mm
c.drawString(20*mm, y, f'格網收斂 (tirusan): {dms(-gamma)}')
y -= 10*mm

c.setFont('Helvetica-Bold', 10)
col_x = [20*mm, 72*mm, 102*mm, 160*mm, 230*mm, 285*mm, 320*mm]
for i, hdr in enumerate(header):
    c.drawString(col_x[i], y, hdr)
y -= 6*mm

c.setFont('Helvetica', 10)
for row in rows:
    for i, v in enumerate(row):
        c.drawString(col_x[i], y, str(v))
    y -= 5*mm

y -= 8*mm
c.setFont('Helvetica-Oblique', 9)
for line in notes:
    c.drawString(20*mm, y, line)
    y -= 4.5*mm

c.save()
print(f'\n📄 PDF 報告已寫入: {pdf_path}')
print(f'   文件大小: {os.path.getsize(pdf_path)} 字節')
print(f'   絕對路徑: {os.path.abspath(pdf_path)}')
