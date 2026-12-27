# Hiệu chỉnh DOT-CCM trên mạng protein nấm (BM3)

Viết và commit trước khi chạy lưới đầy đủ. Không đổi lưới, cách chọn hay tiêu chí sau khi xem kết quả. Báo nguyên trạng.

## Vì sao

Phản biện 2 của bài ICICT (bài 376) nhận xét kết quả trên mạng protein yếu (Bảng 3: MMR 0,370, so với 0,589 của ClusterONE) và đề
nghị tinh chỉnh khâu chọn lõi. Luồng này chỉ hiệu chỉnh DOT-CCM của bài (`dotccm/`, cấu hình v3): không thêm thành phần mới, chỉ tìm
cấu hình phù hợp cho mạng protein trong các tham số mà phương pháp đã có.

## Lưới (648 cấu hình)

| Tham số | Giá trị | v3 |
|---|---|---|
| cây Pha I | có OT (cây đã lưu ở `results/trees/test3`), không OT (dựng mới, lưu ở `results/ppi_tuning/trees_noot`) | có OT |
| chọn tập | Ψ = ρ(1 − φ)\|S\|, mật độ có trọng số thay cho ρ (biến thể "Density for ρ" của Bảng 5) | Ψ |
| H̄ gốc ảo | 1,01 / 1,05 / 1,25 × max h | 1,05 |
| τ | 0,2 / 0,3 / 0,4 | 0,3 |
| m | 3 / 4 / 5 | 5 |
| họ BH Pha II | theo đỉnh / toàn cục | theo đỉnh |
| q | 0,01 / 0,05 / 0,1 | 0,05 |

Giữ nguyên: α = 0,15, ε = 1e−4, s = 200, k = 10, r = 3, η, β = 1, nén log, độ cao đơn điệu, p-value compound Poisson, J = 400.

## Chỉ số

Như Bảng 3 của bài: MMR, Acc, Frac, Cov (độ phủ protein có nhãn) theo CYC2008; ONMI trên đồ thị con các protein có nhãn. Ghi thêm
MMR theo MIPS và SGD (không dùng để chọn).

## Cách chọn

Tiêu chí chọn: MMR trung bình theo CYC2008 (Bảng 3 xếp theo MMR). Hòa (làm tròn 12 chữ số): ít tham số khác v3 hơn, rồi thứ tự lưới.

1. Ước lượng trung thực: kiểm chéo bỏ một mạng. Với mỗi mạng trong 4 mạng, chọn cấu hình trên 3 mạng còn lại, chấm trên mạng bị bỏ ra.
   Trung bình 4 điểm này là con số dùng để so sánh với v3 và các phương pháp khác.
2. Cấu hình chốt: chọn trên cả 4 mạng. Điểm của nó trên BM3 là điểm trong mẫu (lạc quan); chỉ báo kèm, ghi rõ.

## Tiêu chí

Đạt: MMR kiểm chéo − MMR v3 ≥ 0,02. Không đạt: hiệu chỉnh tham số không cải thiện đáng kể trên mạng protein.

## Chạy

    python3 -m experiments.ppi_tuning            # 4 mạng, mỗi mạng một tiến trình
    python3 -m experiments.ppi_tuning report     # results/ppi_tuning/REPORT.md

Kiểm tái tạo: cấu hình v3 phải trùng phủ đã lưu của bài (`results/phase2/test3`) trên cả 4 mạng.

## Đã biết trước khi chạy (ghi để minh bạch)

- Bảng 5 và đoạn độ nhạy của bài đã báo trên BM3: chọn theo mật độ +0,080 ONMI, m = 3 +0,079 ONMI. Lưới này vì thế không mù hoàn toàn
  với BM3.
- Kiểm thử mã trên Collins với 12 cấu hình (cây OT, Ψ, H̄ 1,05, τ 0,3, m ∈ {5, 3}, 6 cấu hình Pha II): v3 trùng phủ của bài
  (MMR 0,335, ONMI 0,491); m = 3 cho MMR 0,552–0,554.

## Hạn chế

Bốn mạng, cùng loài, cùng nguồn phức hợp; kiểm chéo trên 4 mạng có phương sai lớn. Cấu hình chốt chỉ dành cho mạng protein; chưa kiểm
lại trên LFR (BM1, BM2).
