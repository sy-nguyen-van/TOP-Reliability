# Ba bài toán mẫu RBDO

Ba bài toán nhỏ, công thức viết được bằng tay, dùng để học trước khi đọc phần tối ưu topo trong `RBTO/`. Công thức FORM và cách dẫn đạo hàm của β nằm ở [RBTO/README.md](../RBTO/README.md).

```
julia --startup-file=no run_RBDO_examples.jl       # giải, so sánh, vẽ hình
julia --startup-file=no RBDO/verify_rbdo.jl        # kiểm chứng
```

Bài toán chung: tìm biến thiết kế $d$ để $\min f(d)$ với $\beta_j(d)\ge\beta_t=3$, tức $P_f\le 1.35\cdot10^{-3}$. Ba cách giải được so sánh:

- **DTO** (tất định): thay biến ngẫu nhiên bằng giá trị trung bình, yêu cầu $G\ge0$.
- **RIA**: ràng buộc trực tiếp $\beta\ge\beta_t$.
- **PMA**: ràng buộc $G_p=\min_{\|u\|=\beta_t}G\ge0$.

## 1. Bài toán toán học chuẩn

$X_i\sim N(d_i,\,0.3^2)$: biến thiết kế là **trung bình** của biến ngẫu nhiên.

$$\min\ d_1+d_2,\qquad 0\le d_i\le10$$

$$G_1=\frac{X_1^2X_2}{20}-1,\quad G_2=\frac{(X_1+X_2-5)^2}{30}+\frac{(X_1-X_2-12)^2}{120}-1,\quad G_3=\frac{80}{X_1^2+8X_2+5}-1$$

![Bài toán toán học](../outputs/RBDO_examples/math_benchmark.png)

Vòng tròn nét đứt có bán kính $\beta_t\sigma=0.9$. Nghiệm RBDO lùi vào miền an toàn cho tới khi vòng tròn chỉ còn tiếp xúc với $G_1=0$ và $G_2=0$.

## 2. Dầm công-xôn chịu uốn hai phương

Tiết diện $b\times h$, dài $L=1000$ mm, chuyển vị đầu dầm không quá 5 mm.

$$\min\ bh,\qquad \delta=\frac{4L^3}{E}\sqrt{\left(\frac{F_y}{bh^3}\right)^2+\left(\frac{F_x}{b^3h}\right)^2},\qquad G=1-\frac{\delta}{5}$$

| Biến | Phân phối | Trung bình | Độ lệch chuẩn |
|---|---|---|---|
| $F_x$ (N) | Chuẩn | 500 | 100 |
| $F_y$ (N) | Gumbel | 1000 | 150 |
| $E$ (MPa) | Lognormal | 210 000 | 10 500 |

## 3. Giàn phẳng 10 thanh

Biến thiết kế là 10 diện tích tiết diện (50–5000 mm²), ô giàn 1000 mm. Tải $P_1$, $P_2$ hướng xuống ở nút 2 và nút 4. Mục tiêu là thể tích nhỏ nhất, chuyển vị đứng của nút 1 và nút 2 không quá 5 mm.

| Biến | Phân phối | Trung bình | Độ lệch chuẩn |
|---|---|---|---|
| $P_1$, $P_2$ (N) | Gumbel, tương quan 0.3 | 50 000 | 7 500 |
| $E$ (MPa) | Lognormal | 210 000 | 10 500 |

![Giàn 10 thanh](../outputs/RBDO_examples/truss.png)

Thanh màu xám là thanh ở cận dưới 50 mm².

## 4. Kết quả

β và $P_f$ là của trạng thái giới hạn nguy hiểm nhất trong mỗi bài. Monte Carlo dùng $10^6$ mẫu. "Số lần gọi $G$" đếm mỗi lần tính $G$ kèm đạo hàm.

| Bài toán | Cách giải | Hàm mục tiêu | β | $P_f$ FORM | $P_f$ Monte Carlo | Vòng lặp | Số lần gọi $G$ |
|---|---|---|---|---|---|---|---|
| Toán học | DTO | 5.1765 | 0.00 | 0.500 | 0.518 | 9 | 27 |
| | RIA | 6.7257 | 3.00 | 1.35e-3 | 1.47e-3 | 7 | 294 |
| | PMA | 6.7257 | 3.00 | 1.35e-3 | 1.47e-3 | 8 | 219 |
| Dầm (mm²) | DTO | 1951.8 | 0.08 | 0.467 | 0.508 | 16 | 16 |
| | RIA | 2364.6 | 3.00 | 1.35e-3 | 2.20e-3 | 13 | 245 |
| | PMA | 2364.6 | 3.00 | 1.35e-3 | 2.20e-3 | 12 | 216 |
| Giàn (mm³) | DTO | 4.067e6 | 0.18 | 0.430 | 0.448 | 23 | 46 |
| | RIA | 6.457e6 | 3.00 | 1.35e-3 | 1.46e-3 | 27 | 503 |
| | PMA | 6.457e6 | 3.00 | 1.35e-3 | 1.46e-3 | 34 | 613 |

Nhận xét:

- Thiết kế tất định nằm ngay trên biên ràng buộc nên xác suất hỏng khoảng 45–52%.
- Đạt β = 3 phải trả thêm 30% (toán học), 21% (dầm) và 59% (giàn) giá trị hàm mục tiêu.
- RIA và PMA cho cùng nghiệm. PMA gọi hàm ít hơn ở hai bài đầu, nhiều hơn ở bài giàn.
- **FORM không phải lúc nào cũng chính xác:** ở bài dầm, $P_f$ thật (Monte Carlo) lớn hơn FORM khoảng 1.6 lần, vì mặt $G=0$ cong tại điểm thiết kế. Thiết kế đạt β = 3 theo FORM nhưng xác suất hỏng thật là 2.2e-3, vượt mức 1.35e-3.

## 5. Độ bền của thuật toán

RIA có thể không hội tụ khi thiết kế ở xa mục tiêu (trong phép thử, chỉ khi |β| > 3). Khi đó bộ giải tạm dùng PMA cho ràng buộc đó; hai ràng buộc tương đương nhau. Trong các kết quả trên điều này không xảy ra lần nào.

## 6. Thêm bài toán mới

Viết một hàm trả về `RBDOProblem` như trong `problems.jl`. Mỗi trạng thái giới hạn là hàm `(d, x) -> (G, dG/dx, dG/dd)`. Nên kiểm tra đạo hàm bằng sai phân như trong `verify_rbdo.jl` trước khi tối ưu.
