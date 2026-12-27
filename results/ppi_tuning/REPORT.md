# Hiệu chỉnh DOT-CCM trên mạng protein nấm (BM3)

Sinh bằng `python3 -m experiments.ppi_tuning report`. Kế hoạch: `PLAN.md`. Chỉ số theo Bảng 3 của bài: ONMI trên protein có nhãn, MMR, Acc, Frac, Cov (độ phủ protein có nhãn), tham chiếu CYC2008.

Lưới: 648 cấu hình (cây ot/noot; chọn tập psi/density; H gốc 1.01/1.05/1.25; tau 0.2/0.3/0.4; m 3/4/5; họ BH node/global; q 0.01/0.05/0.1).

## Kiểm tái tạo

Cấu hình v3 trùng phủ đã lưu của bài: 4/4 mạng.
Trung bình v3 (ONMI | MMR | Acc | Frac | Cov): 0.487 | 0.370 | 0.688 | 0.677 | 0.969 (Bảng 3: 0.487 | 0.370 | 0.688 | 0.677 | 0.969).

## Kiểm chéo bỏ một mạng (ước lượng trung thực)

Với mỗi mạng: chọn cấu hình có MMR trung bình lớn nhất trên 3 mạng còn lại (hòa: ít thay đổi so với v3), rồi chấm trên mạng bị bỏ ra.

| Mạng bỏ ra | Cấu hình chọn (khác v3) | ONMI | MMR | Acc | Frac | Cov | MMR v3 | MMR ClusterONE |
|---|---|---|---|---|---|---|---|---|
| gavin2006 | chọn tập density, tau 0.4, m 3, q 0.1 | 0.633 | 0.570 | 0.726 | 0.853 | 0.969 | 0.389 | 0.612 |
| krogan2006_core | cây noot, chọn tập density, tau 0.4, m 3 | 0.637 | 0.557 | 0.720 | 0.817 | 0.921 | 0.394 | 0.581 |
| krogan2006_extended | chọn tập density, tau 0.4, m 3, q 0.1 | 0.610 | 0.506 | 0.699 | 0.758 | 0.889 | 0.364 | 0.526 |
| collins2007 | chọn tập density, tau 0.4, m 3, q 0.1 | 0.702 | 0.627 | 0.760 | 0.917 | 0.993 | 0.335 | 0.639 |
| **trung bình** | | 0.646 | 0.565 | 0.726 | 0.836 | 0.943 | 0.370 | 0.589 |

MMR kiểm chéo − v3: +0.195; ONMI kiểm chéo − v3: +0.158.

## Cấu hình chốt (chọn trên cả 4 mạng)

Cấu hình: `ot|density|r1.05|t0.4|m3|node|q0.1` (khác v3: chọn tập density, tau 0.4, m 3, q 0.1).

Điểm trên chính 4 mạng đã dùng để chọn (lạc quan, không dùng làm ước lượng hiệu năng):

| Mạng | ONMI | MMR | Acc | Frac | Cov | MMR v3 |
|---|---|---|---|---|---|---|
| gavin2006 | 0.633 | 0.570 | 0.726 | 0.853 | 0.969 | 0.389 |
| krogan2006_core | 0.643 | 0.570 | 0.728 | 0.858 | 0.929 | 0.394 |
| krogan2006_extended | 0.610 | 0.506 | 0.699 | 0.758 | 0.889 | 0.364 |
| collins2007 | 0.702 | 0.627 | 0.760 | 0.917 | 0.993 | 0.335 |
| **trung bình** | 0.647 | 0.568 | 0.728 | 0.847 | 0.945 | 0.370 |

Tham chiếu khác (không dùng để chọn; phức hợp chồng nhiều với CYC2008), MMR trung bình:

| Tham chiếu | v3 | chốt |
|---|---|---|
| MIPS | 0.259 | 0.367 |
| SGD | 0.321 | 0.483 |

## 10 cấu hình đứng đầu theo MMR trung bình (mô tả, trên chính BM3)

| Cấu hình | ONMI | MMR | Acc | Frac | Cov |
|---|---|---|---|---|---|
| `ot|density|r1.01|t0.4|m3|node|q0.1` | 0.647 | 0.568 | 0.728 | 0.847 | 0.945 |
| `ot|density|r1.05|t0.4|m3|node|q0.1` | 0.647 | 0.568 | 0.728 | 0.847 | 0.945 |
| `ot|density|r1.25|t0.4|m3|node|q0.1` | 0.647 | 0.568 | 0.728 | 0.847 | 0.945 |
| `noot|density|r1.01|t0.4|m3|node|q0.1` | 0.649 | 0.567 | 0.725 | 0.842 | 0.943 |
| `noot|density|r1.05|t0.4|m3|node|q0.1` | 0.649 | 0.567 | 0.725 | 0.842 | 0.943 |
| `noot|density|r1.25|t0.4|m3|node|q0.1` | 0.649 | 0.567 | 0.725 | 0.842 | 0.943 |
| `noot|density|r1.01|t0.4|m3|node|q0.05` | 0.648 | 0.565 | 0.727 | 0.838 | 0.940 |
| `noot|density|r1.05|t0.4|m3|node|q0.05` | 0.648 | 0.565 | 0.727 | 0.838 | 0.940 |
| `noot|density|r1.25|t0.4|m3|node|q0.05` | 0.648 | 0.565 | 0.727 | 0.838 | 0.940 |
| `ot|density|r1.01|t0.4|m3|node|q0.05` | 0.646 | 0.564 | 0.729 | 0.839 | 0.940 |

## Ảnh hưởng từng tham số (MMR trung bình tốt nhất khi cố định giá trị; mô tả)

| Tham số | Giá trị: MMR tốt nhất |
|---|---|
| cây | ot: 0.568; noot: 0.567 |
| chọn tập | psi: 0.532; density: 0.568 |
| H gốc | 1.01: 0.568; 1.05: 0.568; 1.25: 0.568 |
| tau | 0.2: 0.549; 0.3: 0.562; 0.4: 0.568 |
| m | 3: 0.568; 4: 0.507; 5: 0.444 |
| họ BH | node: 0.568; global: 0.561 |
| q | 0.01: 0.561; 0.05: 0.565; 0.1: 0.568 |

## Kết luận theo kế hoạch

**Đạt**: MMR kiểm chéo tăng +0.195 ≥ 0,02 so với v3.
