# RBTO-FORM: tối ưu hóa cấu trúc dựa trên độ tin cậy

## 1. Bài toán

Biến thiết kế là mật độ phần tử $\rho\in[0,1]^n$. Vectơ ngẫu nhiên là $X=[P_1,\dots,P_{n_l},E]$: các thành phần tải trọng và mô đun đàn hồi.

$$
\min_{\rho}\; V(\rho)\quad\text{với}\quad \beta_j(\rho)\ge\beta_t,\quad j=1,\dots,m
\qquad\Leftrightarrow\qquad P_{f,j}\approx\Phi(-\beta_j)\le\Phi(-\beta_t)
$$

Hàm trạng thái giới hạn ($G>0$: an toàn, $G\le 0$: phá hủy):

| Trạng thái giới hạn | $G$ | Đáp ứng |
|---|---|---|
| `ComplianceLS` | $\ln(C_{lim}/C)$ | $C = P^TA(\rho)P/E$ |
| `DisplacementLS` | $1-d/d_{lim}$ | $d = a(\rho)^TP/E$ |

Dạng logarit có cùng mặt phá hủy với $C_{lim}-C$ nên cho cùng $\beta$, nhưng gần tuyến tính hơn nên FORM hội tụ nhanh hơn.

Mật độ vật lý: $\tilde\rho = H\rho$ (lọc), $\bar\rho = \text{Heaviside}(\tilde\rho)$ (chiếu), hệ số độ cứng $s_e = x_{min}+(1-x_{min})\bar\rho_e^{\,p}$ (SIMP).

## 2. Tách biến ngẫu nhiên khỏi bài toán FEM

Phương trình cân bằng là $E\,K_0(\rho)\,U=\sum_i P_i f_i$, với $K_0$ lắp ghép ứng với $E=1$. Vì $K_0$ không phụ thuộc $X$, chỉ cần **một lần phân tích Cholesky** và một lần giải cho mỗi mẫu tải để có

$$A_{ij}=f_i^TK_0^{-1}f_j,\qquad a_i=f_i^TK_0^{-1}l$$

Sau đó $G$ và $\partial G/\partial X$ tính được cho mọi $X$ mà không phải giải lại FEM. Vòng lặp FORM vì vậy gần như không tốn thêm chi phí.

## 3. FORM

Biến đổi $u\to X$, với $u$ chuẩn tắc độc lập: $z=Lu$, $x_i=F_i^{-1}(\Phi(z_i))$. Có sẵn phân phối Normal, LogNormal và Gumbel (cực đại). $LL^T=R_0$ là ma trận tương quan **của $z$**, không phải của $X$.

**RIA** (tìm chỉ số độ tin cậy) dùng thuật toán HL-RF cải tiến có tìm kiếm theo đường:

$$\beta=\min\|u\|\ \text{ với }\ G(\rho,u)=0,\qquad u^*=\beta\alpha,\quad \alpha=-\nabla_uG/\|\nabla_uG\|$$

$\beta$ có dấu: âm khi điểm trung vị $u=0$ đã phá hủy.

**PMA** (bài toán ngược, dùng để đối chứng hoặc thay thế):

$$G_p=\min G(\rho,u)\ \text{ với }\ \|u\|=\beta_t,\qquad \beta\ge\beta_t\Leftrightarrow G_p\ge0$$

## 4. Đạo hàm giải tích của $\beta$ theo biến thiết kế

Lấy vi phân $G(\rho,u^*(\rho))=0$:

$$\frac{\partial G}{\partial\rho}+\nabla_uG^T\frac{du^*}{d\rho}=0$$

Từ $\beta^2=u^{*T}u^*$ và $u^*=-\beta\,\nabla_uG/\|\nabla_uG\|$ suy ra

$$\frac{d\beta}{d\rho}=\frac{u^{*T}}{\beta}\frac{du^*}{d\rho}=-\frac{\nabla_uG^T}{\|\nabla_uG\|}\frac{du^*}{d\rho}
\quad\Rightarrow\quad
\boxed{\frac{d\beta}{d\rho}=\frac{1}{\|\nabla_uG\|}\left.\frac{\partial G}{\partial\rho}\right|_{u^*}}$$

Không cần đạo hàm bậc hai và không cần $du^*/d\rho$. Với PMA: $dG_p/d\rho=\partial G/\partial\rho|_{u^*}$. Với xác suất phá hủy: $dP_f/d\rho=-\varphi(\beta)\,d\beta/d\rho$.

Đạo hàm riêng tại điểm thiết kế (MPP) theo phương pháp liên hợp, với $U_P=\sum_iP_i^*U_i$ và $W=K_0^{-1}l$:

$$\frac{\partial G_C}{\partial s_e}=\frac{U_{P,e}^TK_e^0U_{P,e}}{P^TAP},\qquad
\frac{\partial G_d}{\partial s_e}=\frac{W_e^TK_e^0U_{P,e}}{E\,d_{lim}}$$

rồi áp dụng quy tắc dây chuyền $\dfrac{\partial G}{\partial\rho}=H^T\left(\dfrac{ds}{d\tilde\rho}\odot\dfrac{\partial G}{\partial s}\right)$. Các nghiệm $U_i$, $W$ đã có từ bước 2 nên **không cần giải thêm hệ phương trình nào**.

## 5. Thuật toán

1. Lọc, chiếu, lắp $K_0$, phân tích Cholesky, tính $A$, $a$.
2. FORM cho từng trạng thái giới hạn, khởi động từ MPP của vòng trước.
3. Tính $\beta$, $d\beta/d\rho$, $V$, $dV/d\rho$.
4. Cập nhật $\rho$ bằng MMA (`optimization/mma1999.jl`). Nếu một bước làm ràng buộc xấu đi rõ rệt (ví dụ đứt thanh mảnh) thì bỏ bước đó, giảm nửa giới hạn di chuyển và khởi động lại MMA.
5. Lặp tới khi $V$ dừng và ràng buộc thỏa 3 vòng liên tiếp, rồi tăng hệ số chiếu 1 → 32.

## 6. Tệp

| Tệp | Nội dung |
|---|---|
| `random_variables.jl` | Phân phối và phép biến đổi $u\to X$ |
| `form.jl` | RIA, PMA, Monte Carlo |
| `rbto_model.jl` | FEM, trạng thái giới hạn, đạo hàm |
| `rbto_optimize.jl` | Vòng lặp MMA cho RIA, PMA và DTO (tất định) |
| `verify_rbto.jl` | Kiểm chứng |
| `../run_RBTO_cantilever2d.jl` | Bài toán mẫu |

## 7. Phạm vi và giới hạn

- FORM tuyến tính hóa mặt phá hủy tại MPP, nên $P_f$ là xấp xỉ. Hãy kiểm tra thiết kế cuối bằng Monte Carlo, như bài toán mẫu đã làm.
- Mỗi ràng buộc được kiểm soát riêng, chưa xét độ tin cậy hệ thống.
- $E$ là một biến ngẫu nhiên chung cho toàn kết cấu. Nếu $E$ biến thiên theo không gian thì $K_0$ phụ thuộc $X$, và phép tách ở mục 2 không còn dùng được.
- Chưa có trạng thái giới hạn về ứng suất. Mô hình hiện là 2D, đàn hồi tuyến tính.
