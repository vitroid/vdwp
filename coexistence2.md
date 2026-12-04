# 2成分混合ガス包接水和物の共存組成領域と構造相転移の理論（液相水領域）

[coexistence1.md](coexistence1.md) の単成分理論を、水（$w$）と 2 成分ゲストガス（成分 1: $\mathrm{CH_4}$、成分 2: $\mathrm{C_2H_6}$）からなる **3 成分系**、さらに **構造 I 型（sI）と構造 II 型（sII）の競合** へと拡張する。

メタン単成分・エタン単成分はいずれも sI を形成するにもかかわらず、両者を混合した中間組成では sII が安定化することが知られている（Subramanian et al., 2000; Ballard & Sloan, 2000）。本稿では、固定圧力 $P$ の下で温度 $T$ と水和物組成 $(r_1, r_2) = (N_1/N_w,\, N_2/N_w)$ が作る **3 次元の多相共存図（sI と sII が重なり合う立体山体）** を厳密に算出するための統計熱力学的定式化と計算アルゴリズムを示す。

---

## 1. 3 成分系のギブズの相律と 3 次元相図の幾何構造

成分数 $C = 3$（水・メタン・エタン）では、ギブズの相律より自由度は $F = C + 2 - \Pi = 5 - \Pi$ である。圧力を固定した定圧断面（$F_P = 4 - \Pi$）および等温・定圧断面（$F_{T,P} = 3 - \Pi$）に現れる相平衡の幾何学的次元は次の通りである。

| 相数 $\Pi$ | 代表的な平衡 | 等温・定圧断面 $(r_1, r_2)$ ($F_{T,P}$) | 定圧 3 次元空間 $(r_1, r_2, T)$ ($F_P$) |
| :---: | :--- | :--- | :--- |
| 1 | 単相水和物 $\mathrm{sI}$ または $\mathrm{sII}$ | **2 次元領域（面）** | **3 次元立体（山体の内部）** |
| 2 | $L_w + H_\alpha$、$H_\alpha + V$、$\mathrm{sI} + \mathrm{sII}$ | **境界曲線（1 次元）** とタイライン帯 | **山体の側面（2 次元曲面）** |
| 3 | $L_w + H_\alpha + V$、$L_w + \mathrm{sI} + \mathrm{sII}$、$\mathrm{sI} + \mathrm{sII} + V$ | **タイ三角形の頂点（0 次元点）** | **山体の稜線（1 次元曲線）** |
| 4 | $L_w + \mathrm{sI} + \mathrm{sII} + V$ | 特定の転移温度でのみ出現 | **不変点（0 次元点：擬四重点）** |

- 単成分（[coexistence1.md](coexistence1.md)）では、固定 $(T, P)$ で水和物の組成幅は 1 次元区間 $[r_{\min}, r_{\max}]$ であり、$(r, T)$ 面でくさび形の三角形になった。
- 2 成分混合ガスでは、固定 $(T, P)$ で sI・sII それぞれの単相水和物が $(r_1, r_2)$ 平面上に **2 次元の安定領域** をもち、温度を上げていくと各領域が縮小して三相共存の **稜線（$L_w + H_\alpha + V$）** に収束する。
- 中間組成で sII の稜線が sI の稜線より高温側へ突き出すため、$(r_1, r_2, T)$（あるいは $(z_2, r, T)$）の 3 次元空間には、**sI の山体と sII の塔状山体が $\mathrm{sI} + \mathrm{sII}$ 二相ギャップを挟んで連なる 2 階建ての立体構造** が現れる。

---

## 2. 多成分 vdWP 理論とグランドポテンシャル表示

### 2.1 ケージ占有率・組成・水の化学ポテンシャル

結晶構造 $\alpha \in \{\mathrm{sI}, \mathrm{sII}\}$ において、水 1 分子あたりのケージ種 $i$ の個数比を $\alpha_i = N_i^\alpha / N_w^\alpha$ とおく：

- **sI（$N_w = 46$）**: $5^{12}$ ケージ $\alpha_{12} = 2/46$、$5^{12}6^2$ ケージ $\alpha_{14} = 6/46$
- **sII（$N_w = 136$）**: $5^{12}$ ケージ $\alpha_{12} = 16/136$、$5^{12}6^4$ ケージ $\alpha_{16} = 8/136$

ゲスト成分 $k \in \{1, 2\}$ の化学ポテンシャルを $\mu_k$、対応する有効フガシティーを $f_k = k_B T \exp(\beta \mu_k)$ と書く（$f_k = 0$ が純成分の極限 $\mu_k \to -\infty$ に滑らかに対応するため、数値計算では $(f_1, f_2) \in \mathbb{R}_{\ge 0}^2$ を使うのが有利である）。

ケージ $i$ に対するゲスト $k$ の LJD 配置自由エネルギーを $f_{i,k}^\alpha(T)$ とすると、Langmuir 定数 $C_{i,k}^\alpha(T) = \frac{1}{k_B T} e^{-\beta f_{i,k}^\alpha(T)}$ を用いて、ケージ占有率 $\theta_{i,k}^\alpha$ と水和物中の水の化学ポテンシャル $\mu_w^\alpha$ は次で与えられる。

$$\theta_{i,k}^\alpha(T, \mathbf{f}) = \frac{C_{i,k}^\alpha(T)\, f_k}{1 + C_{i,1}^\alpha(T)\, f_1 + C_{i,2}^\alpha(T)\, f_2} \tag{1}$$

$$\mu_w^\alpha(T, P, \mathbf{f}) = \mu_w^{\beta,\alpha}(T, P) - RT \sum_{i \in \alpha} \alpha_i \ln\!\left(1 + C_{i,1}^\alpha(T)\, f_1 + C_{i,2}^\alpha(T)\, f_2\right) \tag{2}$$

水和物のゲスト/水組成比ベクトル $\mathbf{r}^\alpha = (r_1^\alpha, r_2^\alpha)$、全ゲスト/水比 $r^\alpha$、および水和物中のゲスト 2（エタン）分率 $z_2^\alpha$ は次式となる。

$$r_k^\alpha(T, \mathbf{f}) = \frac{N_k}{N_w} = \sum_{i \in \alpha} \alpha_i \theta_{i,k}^\alpha(T, \mathbf{f}), \qquad r^\alpha = r_1^\alpha + r_2^\alpha, \qquad z_2^\alpha = \frac{r_2^\alpha}{r_1^\alpha + r_2^\alpha} \tag{3}$$

### 2.2 ギブズ・デュエム関係と共通接平面の等価条件

単位水分子あたりのギブズ自由エネルギー $\tilde{g}^\alpha(\mathbf{r}) = \mu_w^\alpha + r_1 \mu_1 + r_2 \mu_2$ に対し、そのルジャンドル変換（単位水分子あたりのグランドポテンシャル）は水の化学ポテンシャルそのものに等しい：

$$\omega^\alpha(T, P, \mu_1, \mu_2) \equiv \min_{\mathbf{r}} \left[\tilde{g}^\alpha(\mathbf{r}) - r_1 \mu_1 - r_2 \mu_2\right] = \mu_w^\alpha(T, P, \mu_1, \mu_2) \tag{4}$$

$$\frac{\partial \mu_w^\alpha}{\partial \mu_k} = -r_k^\alpha, \qquad -\frac{\partial^2 \mu_w^\alpha}{\partial \mu_k \partial \mu_l} = \frac{\partial r_k^\alpha}{\partial \mu_l} = \beta \sum_{i \in \alpha} \alpha_i \left(\theta_{i,k}^\alpha \delta_{kl} - \theta_{i,k}^\alpha \theta_{i,l}^\alpha\right) \succ 0 \tag{5}$$

式 (5) のヘッセ行列が正定値であるため、各構造 $\alpha$ の自由エネルギー曲面 $g_m^\alpha(x_1, x_2)$ は厳密に下に凸である。また、共通接平面（多相ギブズ自由エネルギー最小化）の条件は、$(\mu_1, \mu_2)$ 平面（あるいは $(f_1, f_2)$ 平面）上の以下の 3 つの単純な不等式と **完全に等価** である。

---

## 3. $(f_1, f_2)$ 空間における相境界の決定

液相水 $L_w$ を基準とした水の化学ポテンシャル差

$$\Phi^\alpha(T, P, \mathbf{f}) \equiv \mu_w^\alpha(T, P, \mathbf{f}) - \mu_w^L(T, P) = \Delta\mu_w^{\beta,\alpha - L}(T, P) + \Delta\mu_w^{H,\alpha}(T, \mathbf{f}) \tag{6}$$

を定義する（$\Phi^L \equiv 0$）。さらに、固定 $(T, P)$ において炭化水素流体相 $F$（気相 $V$、または高圧低温では超臨界流体／液相 $L_{\mathrm{HC}}$）がとり得る平衡フガシティー軌跡を

$$\mathcal{C}_F(T, P) = \left\{\, \mathbf{f}^F(T, P, y_2) = \left(\phi_1(y_2)(1 - y_2)P,\; \phi_2(y_2) y_2 P\right) \;\middle|\; y_2 \in [0, 1] \,\right\} \tag{7}$$

とおく（$(T, P)$ で炭化水素自体が気液二相分離する場合は、PR-EOS の気液平衡タイラインによって不安定ループを切除した外包絡線を用いる）。流体相の化学ポテンシャル領域 $\mathcal{D}_F(T, P)$ は原点 $(0, 0)$ と $\mathcal{C}_F(T, P)$ に挟まれた領域である。

このとき、ある有効フガシティー点 $\mathbf{f} = (f_1, f_2)$ が **単相水和物 $H_\alpha$ として熱力学的に安定であるための必要十分条件** は次である：

1. **流体相に対する安定性（ガスリッチ条件）**: $\mathbf{f} \in \mathcal{D}_F(T, P)$（境界 $\mathbf{f} \in \mathcal{C}_F(T, P)$ で $H_\alpha + V$ 二相共存）
2. **液相水に対する安定性（水リッチ条件）**: $\Phi^\alpha(T, P, \mathbf{f}) \le 0$（等号で $L_w + H_\alpha$ 二相共存）
3. **競合構造に対する安定性**: $\Phi^\alpha(T, P, \mathbf{f}) \le \Phi^{\alpha'}(T, P, \mathbf{f})$（等号で $\mathrm{sI} + \mathrm{sII}$ 二相共存）

この領域 $\Omega_\alpha^{(f)}(T, P) \subset \mathbb{R}_{\ge 0}^2$ を式 (3) の写像 $\mathbf{f} \mapsto \mathbf{r}^\alpha(T, \mathbf{f})$ で組成平面へ写すことで、単相水和物領域 $\Omega_\alpha^{(r)}(T, P)$ とすべての相境界が正確に求まる：

- **水リッチ境界（$L_w + H_\alpha$）**: 方向比 $\lambda \in [0, 1]$ に対し $f_1 = (1 - \lambda) s,\; f_2 = \lambda s$ とおき、$\min(\Phi^{\mathrm{sI}}, \Phi^{\mathrm{sII}}) = 0$ を $s > 0$ について解く。得られた点 $\mathbf{f}^{\min}(\lambda)$ が $\mathcal{D}_F$ に属する範囲で $\mathbf{r}^\alpha(\mathbf{f}^{\min})$ が水リッチ境界を描く（ガスはすべて水和物に吸収され自由気相は生じない）。
- **ガスリッチ境界（$H_\alpha + V$）**: $\mathbf{f} = \mathbf{f}^F(y_2) \in \mathcal{C}_F$ 上で $\Phi^\alpha \le 0$ かつ $\Phi^\alpha \le \Phi^{\alpha'}$ となる区間を $\mathbf{r}^\alpha(\mathbf{f}^F(y_2))$ へ写す（液相水は生じず、水和物とガスのみが共存する）。
- **$\mathrm{sI} + \mathrm{sII}$ 構造境界**: $\Phi^{\mathrm{sI}}(\mathbf{f}) = \Phi^{\mathrm{sII}}(\mathbf{f})$ を満たし、かつ $\Phi^{\mathrm{sI}} \le 0$・$\mathbf{f} \in \mathcal{D}_F$ となる曲線 $\mathbf{f}^{\mathrm{I\text{-}II}}$ を求める。同一の化学ポテンシャル点 $\mathbf{f}^{\mathrm{I\text{-}II}}$ が組成平面上の異なる 2 点 $\mathbf{r}^{\mathrm{sI}}(\mathbf{f}^{\mathrm{I\text{-}II}})$ と $\mathbf{r}^{\mathrm{sII}}(\mathbf{f}^{\mathrm{I\text{-}II}})$ に写像されるため、両者を結ぶ線分群が **$\mathrm{sI} + \mathrm{sII}$ 二相共存ギャップ（タイライン帯）** を形成する。
- **三相共存の稜線（$L_w + H_\alpha + V$）**: 水リッチ境界とガスリッチ境界の交点（$\mathbf{f} \in \mathcal{C}_F$ かつ $\min(\Phi^{\mathrm{sI}}, \Phi^{\mathrm{sII}}) = 0$）が、各 $y_2$ における分解温度 $T_{\mathrm{diss}}(y_2, P)$ を与える。
- **四相不変点（$L_w + \mathrm{sI} + \mathrm{sII} + V$）**: 三相稜線上で $\Phi^{\mathrm{sI}}(\mathbf{f}^F) = \Phi^{\mathrm{sII}}(\mathbf{f}^F) = 0$ を満たす点であり、$\mathrm{sI} \leftrightarrow \mathrm{sII}$ 転移の頂点となる。

---

## 4. なぜメタン–エタン混合系で中間組成のみ sII になるのか

- **純メタン側（$y_2 \to 0$）**: メタンは 12 面体・14 面体・16 面体のいずれにも入る。大ケージ比率が sI（$6/46 = 0.1304$）の方が sII（$8/136 = 0.0588$）より高いため、空格子エネルギー差（$\Delta\mu_w^{0,\mathrm{sI}} > \Delta\mu_w^{0,\mathrm{sII}}$）を乗り越えて **sI が安定** となる。
- **中間組成（sII の出現）**: エタンは 12 面体ケージにはほとんど入れず、大ケージのみを占有する。さらに sI の 14 面体ケージ（$R = 4.30\,\text{Å}$）ではエタンにとってやや窮屈であるのに対し、sII の 16 面体ケージ（$R = 4.73\,\text{Å}$）はエタンを強く安定化する。同時に sII に豊富に存在する 12 面体ケージ（$16/136 = 0.1176$）をメタンが埋めることで、**中間組成域でのみ sII が sI より安定（高分解温度）** となる。
- **高エタン側（$y_2 \to 1$）**: メタンが減少すると sII の 16 個の小ケージが空になりやすく、一方でエタンを収容できる大ケージの割合は sI の方が 2 倍以上大きいため、**再び sI が安定** に戻る。

---

## 5. 使用するモデルパラメータ（1-shell Kihara-LJD + 2 成分 PR-EOS）

### 5.1 空格子基準パラメータ（Parrish & Prausnitz, 1972）

| パラメータ | sI (`CS1`) | sII (`CS2`) |
| :--- | :---: | :---: |
| 水分子数 $N_w$ / ケージ構成 | $46$ ($5^{12}\times 2,\; 5^{12}6^2\times 6$) | $136$ ($5^{12}\times 16,\; 5^{12}6^4\times 8$) |
| 1-shell 半径 $R_i\,[\text{Å}]$ (配位数 $z_i$) | $3.95\,(20),\; 4.30\,(24)$ | $3.91\,(20),\; 4.73\,(28)$ |
| $\Delta\mu_w^0\,[\mathrm{kJ/mol}]$ ($273.15\,\mathrm{K}$) | $1.264$ | $0.8838$ |
| $\Delta h_w^{\beta-\mathrm{ice}}\,[\mathrm{kJ/mol}]$ ($\Delta h_{\mathrm{fus}} = 6.008$) | $1.150$ | $0.808$ |
| $\Delta V_w^{\beta-L}\,[\mathrm{cm^3/mol}]$ | $4.6$ | $5.0$ |
| $\Delta C_p^{\beta-L}\,[\mathrm{J/(mol\cdot K)}]$ | $-38.12 + 0.141(T - 273.15)$ | $-38.12 + 0.141(T - 273.15)$ |

### 5.2 ゲスト分子パラメータ

| ゲスト | $a\,[\text{Å}]$ | $\sigma\,[\text{Å}]$ | $\varepsilon / k_B\,[\mathrm{K}]$ | $T_c\,[\mathrm{K}]$ | $P_c\,[\mathrm{MPa}]$ | $\omega$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{CH_4}$ | $0.3834$ | $3.1650$ | $154.54$ | $190.564$ | $4.5992$ | $0.0115$ |
| $\mathrm{C_2H_6}$ | $0.5651$ | $3.3400$ | $179.62$ | $305.32$ | $4.872$ | $0.0995$ |

> **エタンの $\sigma, \varepsilon$ 選定の根拠（Ballard & Sloan, 2000 に対応）**: 古典的な Parrish & Prausnitz（1972）のエタン値（$\sigma = 3.2641\,\text{Å},\; \varepsilon/k_B = 176.40\,\mathrm{K}$）では 14 面体と 16 面体の自由エネルギー差が小さく、Subramanian et al.（2000）の sI→sII→sI 転移を再現できないことが知られている。ここでは 1-shell Kihara の枠組みで、(1) 純エタンの氷点解離圧 $P_{\mathrm{diss}}(273.15\,\mathrm{K}) = 0.488\,\mathrm{MPa}$ に厳密一致し、(2) Subramanian et al.（2000）が観測した sI→sII→sI 転移域（$y_{\mathrm{C_2H_6}} \approx 0.005\text{–}0.28$）を再現する値として $\sigma_{\mathrm{C_2H_6}} = 3.3400\,\text{Å},\; \varepsilon/k_B = 179.62\,\mathrm{K}$ を採用した。

### 5.3 2 成分 Peng–Robinson 状態方程式（PR-EOS）

混合則 $a_m = \sum_{k,l} y_k y_l \sqrt{a_k a_l}(1 - k_{kl})$（$\mathrm{CH_4}\text{–}\mathrm{C_2H_6}$ では $k_{12} = 0$）、$b_m = \sum_k y_k b_k$ を用い、成分 $k$ のフガシティー係数 $\phi_k$ を

$$\ln\phi_k = \frac{b_k}{b_m}(Z - 1) - \ln(Z - B) - \frac{A}{2\sqrt{2}\,B}\left(\frac{2\sum_l y_l a_{kl}}{a_m} - \frac{b_k}{b_m}\right)\ln\!\left(\frac{Z + (1 + \sqrt{2})B}{Z + (1 - \sqrt{2})B}\right) \tag{8}$$

から求める。3 次方程式が複数の実根をもつ場合は残余ギブズエネルギー $\sum_k y_k \ln\phi_k$ が最小の相を選び、さらに $(T, P)$ において炭化水素流体自体が気液分離を起こす領域では、二相平衡条件 $f_k^L(\mathbf{x}) = f_k^V(\mathbf{y})$ を満たすタイラインにより流体相フガシティー軌跡 $\mathcal{C}_F(T, P)$ の不安定ループを除去する。

---

## 6. 計算結果と 2D・3D 相図（$\mathrm{CH_4} + \mathrm{C_2H_6}$、$P = 50\,\mathrm{atm}$）

[coexistence2.py](coexistence2.py) により、メタン–エタン混合ガスハイドレート（sI / sII 競合）の $P = 50.0\,\mathrm{atm}$ ($5.0663\,\mathrm{MPa}$) における 3 相分解曲線・等温断面・3 次元立体相図を算出した。

```bash
python coexistence2.py -p 50 \
  --plot-2d coexistence2_ch4_c2h6_50atm_2d.png \
  --plot-3d coexistence2_ch4_c2h6_50atm_3d.png
```

### 6.1 四相不変点（$L_w + \mathrm{sI} + \mathrm{sII} + V$ 構造転移点）

| 転移点 | 流体相 $y_2$ | 転移温度 $T\,[\mathrm{K}]$ ($[^\circ\mathrm{C}]$) | sI 共存組成 $(r_1, r_2,\, z_2)$ | sII 共存組成 $(r_1, r_2,\, z_2)$ |
| :--- | :---: | :---: | :---: | :---: |
| **$Q_{\mathrm{low}}$ ($\mathrm{sI} \to \mathrm{sII}$)** | $0.00436$ | $279.813$ ($6.66$) | $(0.1634,\; 0.0039,\; z_2 = 0.023)$ | $(0.1512,\; 0.0091,\; z_2 = 0.057)$ |
| **$Q_{\mathrm{high}}$ ($\mathrm{sII} \to \mathrm{sI}$)** | $0.27976$ | $286.997$ ($13.85$) | $(0.0752,\; 0.0905,\; z_2 = 0.546)$ | $(0.0982,\; 0.0546,\; z_2 = 0.358)$ |

- 気相エタン濃度 **$y_2 \in (0.0044,\; 0.2798)$** の中間領域でのみ **sII が最安定** となり、両端（純メタン側・高エタン側）では **sI が最安定** になる再突入型（re-entrant）構造相転移が明瞭に再現された。
- $Q_{\mathrm{high}}$ において水和物組成は $z_2 = 0.358$（sII）から $z_2 = 0.546$（sI）へと大きく跳躍し、この間に広い **$\mathrm{sI} + \mathrm{sII}$ 二相共存ギャップ** が生じる。

### 6.2 2D 分解曲線と等温断面

![CH4+C2H6 50 atm の 2D 分解曲線と等温断面](coexistence2_ch4_c2h6_50atm_2d.png)

- **パネル (a)**: 3 相分解曲線 $T_{\mathrm{diss}}(y_2)$。破線が準安定枝、実線が最安定構造を示す。$y_2 \approx 0.004\text{–}0.280$ で橙色（sII）が青色（sI）の上へ突き出す。なお $y_2 \approx 0.74\text{–}0.85$ の平坦部は、50 atm でもわずかに残るメタン–エタン流体相自体の気液二相分離（$L_w + \mathrm{sI} + V + L_{\mathrm{HC}}$）に対応する。
- **パネル (b)**: $T = 278.0\,\mathrm{K}$ における有効フガシティー平面 $(f_1, f_2)$ の安定図。黒実線 $\mathcal{C}_F$（ガスリッチ境界）と緑実線（水リッチ境界）に囲まれたレンズ状領域が、2 本の黒破線（$\Phi^{\mathrm{sI}} = \Phi^{\mathrm{sII}}$）によって「低エタン sI・中間 sII・高エタン sI」の 3 領域に分割される。
- **パネル (c), (d)**: 組成平面 $(r_1, r_2)$ の等温断面。$T = 278.0\,\mathrm{K}$ では 3 つの単相島（極小の低エタン sI・中間の sII・高エタン sI）が灰色の $\mathrm{sI} + \mathrm{sII}$ タイラインで結ばれている。$T = 284.0\,\mathrm{K}$（純メタン分解温度 $279.58\,\mathrm{K}$ より高温）では低エタン側の sI 島が消滅し、中間の sII 島と高エタン側の sI 島のみが残る。

### 6.3 3D 立体相図（$(z_2, r, T)$ および $(r_1, r_2, T)$）

![CH4+C2H6 50 atm の 3D 立体相図（sI・sII 山体）](coexistence2_ch4_c2h6_50atm_3d.png)

- 気相組成座標 $(y_2, T)$（6.2 節パネル a）で見ると sII は sI の上に盛り上がる「2 階建て」のように見えるが、**水和物組成空間 $(z_2, r, T)$ や $(r_1, r_2, T)$ の 3D 相図** として描くと、sI と sII は同じ化学ポテンシャル点でも異なるケージ占有組成をもつため、同一組成上で垂直に重なるのではなく **$\mathrm{sI} + \mathrm{sII}$ 二相ギャップの峡谷を隔てて 3 つの薄く鋭い塔状山体** が立ち上がる：
  1. **低エタン sI の尖塔**（$z_2 \approx 0\text{–}0.02$、高さ $279.8\,\mathrm{K}$）
  2. **中間組成 sII の湾曲した山体**（$z_2 \approx 0.06\text{–}0.36$、$r \approx 0.15\text{–}0.16$、高さ $287.0\,\mathrm{K}$）
  3. **高エタン sI の主峰**（$z_2 \approx 0.55\text{–}1.00$、$y_2 \approx 0.80$ 付近でメタンの小ケージ補助占有により純エタン $287.3\,\mathrm{K}$ を超える最高点 **$290.1\,\mathrm{K}$** に到達）
- 各山体の頂上稜線（太実線）が 3 相共存 $L_w + H + V$ を表し、峡谷の頂点を水平に結ぶ黒のタイラインが 4 相不変点 $Q_{\mathrm{low}}, Q_{\mathrm{high}}$（$L_w + \mathrm{sI} + \mathrm{sII} + V$）である。
