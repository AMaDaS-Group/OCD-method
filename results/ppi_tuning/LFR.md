# Cấu hình PPI trên LFR (mô tả)

Sinh bằng `python3 -m experiments.ppi_tuning report-lfr`. Cấu hình PPI `ot|density|r1.05|t0.4|m3|node|q0.1` (chốt trên BM3, xem `REPORT.md`) so với v3, cùng cây Pha I đã lưu. Không chọn lại gì; chỉ để biết cấu hình PPI có dùng chung cho LFR được không.

| Bộ | n | khớp phủ v3 | ONMI v3 | ONMI PPI | Chênh | thắng/thua | p (Wilcoxon) | Omega v3 / PPI | ONF1 v3 / PPI | FDP thêm v3 / PPI |
|---|---|---|---|---|---|---|---|---|---|---|
| BM1 | 36 | 108/108 | 0.703 | 0.704 | +0.001 | 22/12 | 0.29 | 0.725 / 0.725 | 0.684 / 0.698 | 0.013 / 0.035 |
| BM2 | 50 | 50/50 | 0.850 | 0.856 | +0.006 | 25/25 | 0.23 | 0.865 / 0.872 | 0.747 / 0.749 | 0.042 / 0.080 |
| N = 5000 | 6 | 6/6 | 0.989 | 0.969 | -0.020 | 0/6 | 0.031 | 0.993 / 0.984 | 0.953 / 0.913 | 0.325 / 0.464 |

BM1: trung bình theo 36 topology (3 chế độ trọng số), như Bảng 1 của bài. FDP thêm: tỉ lệ mức thuộc Pha II thêm sai (theo `phase2.false_adds`).
