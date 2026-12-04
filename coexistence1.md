# 単成分ガス包接水和物の共存組成幅の理論（液相水領域）

氷点 $T_{\mathrm{ice}}(P)$ 以上、分解温度 $T_{\mathrm{diss}}(P)$ 以下の固定された温度・圧力 $(T, P)$ において、水（$w$）と単成分ゲストガス（$g$）からなる 2 成分系がとる相平衡と、包接水和物相（$\mathrm{H}$）がとり得るガス/水組成比の下限・上限を van der Waals–Platteeuw（vdWP）理論と Lennard-Jones–Devonshire（LJD）モデルに基づいて導出する。

---

## 1. ギブズの相律と相の出現順序

成分数 $C = 2$（水・ゲスト）の系では、ギブズの相律より自由度は $F = C + 2 - \Pi = 4 - \Pi$ である。温度 $T$ と圧力 $P$ を固定すると残る自由度は

$$F_{T,P} = 2 - \Pi$$

となる。したがって固定 $(T, P)$ では：

- **三相共存（$L_w + \mathrm{H} + \mathrm{V}$、$\Pi = 3$）**: 一般の $(T, P)$ では起こらず、特定の分解温度 $T = T_{\mathrm{diss}}(P)$ でのみ成立する。
- **$T_{\mathrm{ice}}(P) < T < T_{\mathrm{diss}}(P)$ のとき**: 全体のガス/水組成比 $r_{\mathrm{tot}} = N_g^{\mathrm{tot}} / N_w^{\mathrm{tot}}$ を $0$ から増加させると、系は次の 3 つの領域を順にたどる。
  1. **水リッチ二相共存領域（$L_w + \mathrm{H}$、$\Pi = 2, F_{T,P} = 0$）**
     $0 < r_{\mathrm{tot}} < r_{\min}(T, P)$。液相水と包接水和物が平衡共存し、ガスは（水への微量溶解を無視すれば）すべて水和物ケージ内に吸着され、自由気相 $\mathrm{V}$ は存在しない。水和物の組成は下限値 $r_{\min}(T, P)$ に固定される。
  2. **包接水和物単相領域（$\mathrm{H}$ のみ、$\Pi = 1, F_{T,P} = 1$）**
     $r_{\min}(T, P) \le r_{\mathrm{tot}} \le r_{\max}(T, P)$。液相水も自由気相も存在せず、水和物のケージ占有率が連続的に変化することで組成幅をもつ。
  3. **ガスリッチ二相共存領域（$\mathrm{H} + \mathrm{V}$、$\Pi = 2, F_{T,P} = 0$）**
     $r_{\mathrm{tot}} > r_{\max}(T, P)$。液相水はすべて水和物化されて消滅し、包接水和物と自由気相 $\mathrm{V}$ が平衡共存する。水和物の組成は上限値 $r_{\max}(T, P)$ に固定される。

以下では、水へのガス溶解（$x_g^L \ll 1$）および高圧気相中の水蒸気（$y_w^V \ll 1$）が無視できるという標準的な近似（純液相水 $a_w = 1$、純気相ガス $y_g = 1$）の下で、$r_{\min}(T, P)$ と $r_{\max}(T, P)$ を導出する。

---

## 2. vdWP 理論による水和物の熱力学関数

単位胞あたりの水分子数を $N_w$、ケージ種 $i$ の個数を $N_i$ とし、水 1 分子あたりのケージ数比を $\alpha_i = N_i / N_w$ とおく（構造 sI では $N_w = 46$、$5^{12}$ ケージが $\alpha_{12} = 2/46$、$5^{12}6^2$ ケージが $\alpha_{14} = 6/46$）。

ゲストの化学ポテンシャルを $\mu_g$、ケージ種 $i$ にゲスト 1 分子を内包したときの配置自由エネルギーを $f_i(T)$ とすると、vdWP 理論より各ケージの占有率 $\theta_i$ と水和物中の水の化学ポテンシャル $\mu_w^H$ は次で与えられる（$\beta = 1 / (RT)$）。

$$\theta_i(T, \mu_g) = \frac{\exp\!\left[\beta(\mu_g - f_i(T))\right]}{1 + \exp\!\left[\beta(\mu_g - f_i(T))\right]} = \frac{C_i(T)\, f_g^*}{1 + C_i(T)\, f_g^*} \tag{1}$$

$$\mu_w^H(T, P, \mu_g) = \mu_w^\beta(T, P) + \Delta\mu_w^H(T, \mu_g) \tag{2}$$

$$\Delta\mu_w^H(T, \mu_g) = -RT \sum_i \alpha_i \ln\!\left(1 + \exp\!\left[\beta(\mu_g - f_i(T))\right]\right) = -RT \sum_i \alpha_i \ln\!\left(1 + C_i(T)\, f_g^*\right) \tag{3}$$

ここで $\mu_w^\beta(T, P)$ は空のホスト格子の化学ポテンシャル、$C_i(T)$ は Langmuir 定数、$f_g^*$ は化学ポテンシャル $\mu_g$ に対応する有効フガシティーである（$\exp[\beta(\mu_g - f_i)] = C_i(T) f_g^*$）。

水和物のガス/水組成比 $r = N_g / N_w$、ゲストモル分率 $x_g$、および水和数 $n_H$ は占有率から次で定まる。

$$r(T, \mu_g) = \frac{N_g}{N_w} = \sum_i \alpha_i \theta_i(T, \mu_g), \qquad x_g = \frac{r}{1 + r}, \qquad n_H = \frac{1}{r} \tag{4}$$

### ギブズ・デュエム関係と自由エネルギーの凸性

式 (3), (4) より、定温・定圧で $\mu_g$ を変化させると

$$\left(\frac{\partial \mu_w^H}{\partial \mu_g}\right)_{T,P} = -\sum_i \alpha_i \theta_i = -r \quad \Longleftrightarrow \quad \mathrm{d}\mu_w^H + r\,\mathrm{d}\mu_g = 0 \tag{5}$$

というギブズ・デュエム関係が自動的に満たされる。また、

$$\left(\frac{\partial r}{\partial \mu_g}\right)_{T,P} = \beta \sum_i \alpha_i \theta_i (1 - \theta_i) > 0 \tag{6}$$

より、$r$ は $\mu_g$ の狭義単調増加関数（同時に $\mu_w^H$ は $\mu_g$ の狭義単調減少関数）である。

全モル数 $N_w + N_g$ あたりのギブズ自由エネルギー $g_m(x_g) = (1 - x_g)\mu_w^H + x_g \mu_g$ を $x_g$ で微分すると、

$$\frac{\partial g_m}{\partial x_g} = \mu_g - \mu_w^H, \qquad \frac{\partial^2 g_m}{\partial x_g^2} = \frac{1}{(1 - x_g)^3} \left(\frac{\partial r}{\partial \mu_g}\right)^{-1} > 0 \tag{7}$$

となり、$g_m(x_g)$ は組成区間 $0 < x_g < x_{\mathrm{stoich}}$（$x_{\mathrm{stoich}} = \frac{\sum_i \alpha_i}{1 + \sum_i \alpha_i}$）で厳密に下に凸な曲線を描く。

---

## 3. 共通接線則による 2 つの境界組成の決定

曲線 $g_m(x_g)$ 上の点 $x_g$ における接線は $y(x) = \mu_w^H + (\mu_g - \mu_w^H)x$ であり、

- $x = 0$ での切片が $y(0) = \mu_w^H$
- $x = 1$ での切片が $y(1) = \mu_g$

に一致する。一方、純液相水は $(x = 0,\, g_m = \mu_w^L(T, P))$、純気相ガスは $(x = 1,\, g_m = \mu_g^V(T, P))$ の 1 点で表される。

```text
 g_m
  |
  * (0, mu_w^L)   <--- 水リッチ共通接線: 切片 y(0) = mu_w^H = mu_w^L
  |  \
  |   \   Hydrate g_m(x_g)
  |    \___*-----------*___
  |      x_min       x_max \
  |                         \   <--- ガスリッチ共通接線: 切片 y(1) = mu_g = mu_g^V
  |                          * (1, mu_g^V)
  +------------------------------------------- x_g
  0   [Lw+H]   [ H ]       [H+V]              1
```

この共通接線条件から、2 つの境界組成は次のように一意に決定される。

### 3.1 水リッチ境界（$L_w + \mathrm{H}$ 平衡）：下限組成 $r_{\min}(T, P)$

点 $(0, \mu_w^L)$ から水和物曲線 $g_m(x_g)$ に引いた接線の接点条件は、水和物と液相水の間で水の化学ポテンシャルが等しいことである。

$$\mu_w^H(T, P, \mu_g^{\min}) = \mu_w^L(T, P) \tag{8}$$

空格子と液相水の差 $\Delta\mu_w^{\beta - L}(T, P) \equiv \mu_w^\beta(T, P) - \mu_w^L(T, P)$ を用いて書き換えると、未知数 $\mu_g^{\min}$（あるいは有効フガシティー $f_g^{\min}$）に対する 1 変数方程式

$$\Delta\mu_w^{\beta - L}(T, P) - RT \sum_i \alpha_i \ln\!\left(1 + \exp\!\left[\beta(\mu_g^{\min} - f_i(T))\right]\right) = 0 \tag{9}$$

を得る。

- $T < T_{\mathrm{diss}}(P)$ では、自由気相の化学ポテンシャル $\mu_g^V(T, P)$ に対して $\Delta\mu_w^{\beta - L} + \Delta\mu_w^H(T, \mu_g^V) < 0$ であり、$\mu_g \to -\infty$ では $\Delta\mu_w^{\beta - L} > 0$ である。
- 左辺は $\mu_g^{\min}$ に関して狭義単調減少なので、式 (9) は **$\mu_g^{\min}(T, P) < \mu_g^V(T, P)$ を満たす一意の解**をもつ。
- このとき、ゲストの化学ポテンシャルが自由気相の値より低いため、気相は熱力学的に不安定となり出現しない（ガスはすべて水和物に吸収される）。

解 $\mu_g^{\min}(T, P)$ を式 (1), (4) に代入すると、水リッチ境界でのケージ占有率と下限組成比が得られる。

$$\theta_i^{\min}(T, P) = \frac{\exp\!\left[\beta(\mu_g^{\min} - f_i(T))\right]}{1 + \exp\!\left[\beta(\mu_g^{\min} - f_i(T))\right]}, \qquad r_{\min}(T, P) = \sum_i \alpha_i \theta_i^{\min}(T, P) \tag{10}$$

> **物理的な対応関係**: 式 (9) は、温度 $T$ における三相平衡の解離フガシティー $f_g^{\mathrm{diss}}(T)$ を求める式と、圧力項 $\Delta V_w^{\beta - L} (P - P_{\mathrm{diss}}(T))$ のわずかな差を除いて同一である。したがって水リッチ共存では、水和物は外部圧力 $P$ ではなく「その温度 $T$ で液相水と釣り合う最小の有効フガシティー $f_g^{\min}(T, P) < f_g^V(T, P)$」に相当する占有率をとる。

---

### 3.2 ガスリッチ境界（$\mathrm{H} + \mathrm{V}$ 平衡）：上限組成 $r_{\max}(T, P)$

点 $(1, \mu_g^V)$ から水和物曲線 $g_m(x_g)$ に引いた接線の接点条件は、水和物と自由気相の間でゲストの化学ポテンシャルが等しいことである。

$$\mu_g^{\max}(T, P) = \mu_g^V(T, P) \quad \Longleftrightarrow \quad f_g^{\max}(T, P) = f_g^V(T, P) \tag{11}$$

このとき $T < T_{\mathrm{diss}}(P)$ なので $\mu_w^H(T, P, \mu_g^V) < \mu_w^L(T, P)$ となり、液相水は熱力学的に不安定となって出現しない。

式 (11) をそのまま式 (1), (4) に代入することで（非線形方程式を解くことなく陽に）、ガスリッチ境界でのケージ占有率と上限組成比が得られる。

$$\theta_i^{\max}(T, P) = \frac{\exp\!\left[\beta(\mu_g^V(T, P) - f_i(T))\right]}{1 + \exp\!\left[\beta(\mu_g^V(T, P) - f_i(T))\right]}, \qquad r_{\max}(T, P) = \sum_i \alpha_i \theta_i^{\max}(T, P) \tag{12}$$

---

### 3.3 分解温度 $T_{\mathrm{diss}}(P)$ での収束

温度 $T$ を上げていくと $\mu_g^{\min}(T, P)$ は上昇し、ちょうど分解温度 $T = T_{\mathrm{diss}}(P)$ において

$$\mu_g^{\min}(T_{\mathrm{diss}}, P) = \mu_g^V(T_{\mathrm{diss}}, P)$$

となる。この点では 2 本の接線が 1 本の共通接線に一致し、

$$r_{\min}(T_{\mathrm{diss}}, P) = r_{\max}(T_{\mathrm{diss}}, P)$$

となって水和物の組成幅 $\Delta r = r_{\max} - r_{\min}$ はゼロに閉じる。$T > T_{\mathrm{diss}}(P)$ では $\mu_g^{\min} > \mu_g^V$ となり、水和物相は完全に分解して $L_w + \mathrm{V}$ となる。

---

## 4. 各物理量の具体的な計算式

### 4.1 LJD（Kihara）モデルによるケージ自由エネルギー $f_i(T)$

球殻半径 $R_i$、配位数 $z_i$ のケージ内の球対称 Kihara セルポテンシャル $w_i(r)$ は次式で与えられる（[ljd/ljd.py](ljd/ljd.py) の `cellpotential`）。

$$w_i(r) = 2 z_i \varepsilon \left[ \frac{\sigma^{12}}{R_i^{11} r} \left(\delta^{10} + \frac{a}{R_i} \delta^{11}\right) - \frac{\sigma^{6}}{R_i^{5} r} \left(\delta^{4} + \frac{a}{R_i} \delta^{5}\right) \right] \tag{13}$$

$$\delta^N = \frac{1}{N} \left[ \left(1 - \frac{r}{R_i} - \frac{a}{R_i}\right)^{-N} - \left(1 + \frac{r}{R_i} - \frac{a}{R_i}\right)^{-N} \right]$$

配置積分によるケージ自由エネルギー（運動エネルギーの共通因子を除いた形）は

$$f_i(T) = -\frac{1}{\beta} \ln\!\left( 4\pi \int_0^{R_i - a} \exp\!\left[-\beta w_i(r)\right] r^2\,\mathrm{d}r \right) \tag{14}$$

であり、[ljd/ljd.py](ljd/ljd.py) の `fvalue2(R, z, sigma, epsilon, beta, a=a)` で計算される（体積単位は $\mathrm{m}^3$、エネルギー単位は $\mathrm{kJ/mol}$）。

### 4.2 気相の化学ポテンシャル $\mu_g^V(T, P)$ と Peng–Robinson 状態方程式

式 (14) と運動エネルギー因子を揃えた気相の化学ポテンシャルは、フガシティー $f_g^V(T, P) = \phi(T, P) P$ を用いて

$$\mu_g^V(T, P) = -RT \ln\!\left(\frac{k_B T}{f_g^V(T, P)}\right) \tag{15}$$

と書ける（[vdwp/chempot.py](vdwp/chempot.py) の `ideal_gas_chemical_potential(T, f_g)`）。このとき

$$\exp\!\left[\beta(\mu_g^V - f_i)\right] = \frac{f_g^V}{k_B T} \cdot 4\pi \int_0^{R_i - a} e^{-\beta w_i(r)} r^2\,\mathrm{d}r = C_i(T)\, f_g^V$$

となり、古典的な Langmuir 定数表現と厳密に一致する。

高圧（50 atm $\approx 5.066\,\mathrm{MPa}$）での実在気体効果を取り込むため、Peng–Robinson 状態方程式（PR-EOS）から圧縮係数 $Z$ とフガシティー係数 $\phi$ を求める：

$$Z^3 - (1 - B) Z^2 + (A - 3B^2 - 2B) Z - (AB - B^2 - B^3) = 0 \tag{16}$$

$$\ln\phi = (Z - 1) - \ln(Z - B) - \frac{A}{2\sqrt{2}\,B} \ln\!\left(\frac{Z + (1 + \sqrt{2})B}{Z + (1 - \sqrt{2})B}\right) \tag{17}$$

ここで $A = \frac{a_{\mathrm{PR}} P}{(RT)^2},\; B = \frac{b_{\mathrm{PR}} P}{RT}$、$a_{\mathrm{PR}} = 0.45724 \frac{(RT_c)^2}{P_c} \left[1 + \kappa\left(1 - \sqrt{T/T_c}\right)\right]^2$、$b_{\mathrm{PR}} = 0.07780 \frac{RT_c}{P_c}$、$\kappa = 0.37464 + 1.54226\omega - 0.26992\omega^2$ である。メタンでは $T_c = 190.564\,\mathrm{K},\; P_c = 4.5992\,\mathrm{MPa},\; \omega = 0.0115$。

### 4.3 空格子と液相水の化学ポテンシャル差 $\Delta\mu_w^{\beta - L}(T, P)$

Parrish & Prausnitz（1972）および Holder ら（1980）の標準熱力学積分を用いる（$T_0 = 273.15\,\mathrm{K},\; P_0 = 0$）：

$$\frac{\Delta\mu_w^{\beta - L}(T, P)}{RT} = \frac{\Delta\mu_w^0}{RT_0} - \int_{T_0}^{T} \frac{\Delta h_w^{\beta - L}(T')}{R T'^2}\,\mathrm{d}T' + \frac{\Delta V_w^{\beta - L} (P - P_0)}{RT} \tag{18}$$

$$\Delta h_w^{\beta - L}(T) = \Delta h_w^0 + \int_{T_0}^{T} \Delta C_p(T')\,\mathrm{d}T', \qquad \Delta C_p(T) = a_{C_p} + b_{C_p}(T - T_0) \tag{19}$$

構造 sI に対する Parrish & Prausnitz（1972）のパラメータ：

- $\Delta\mu_w^0 = 1264\,\mathrm{J/mol}$
- $\Delta h_w^0 = \Delta h_w^{\beta - \mathrm{ice}} - \Delta h_{\mathrm{fus}} = 1150 - 6008 = -4858\,\mathrm{J/mol}$
- $\Delta V_w^{\beta - L} = 4.6\,\mathrm{cm^3/mol}$
- $a_{C_p} = -38.12\,\mathrm{J/(mol\cdot K)},\; b_{C_p} = 0.141\,\mathrm{J/(mol\cdot K^2)}$

メタンに対する Kihara-LJD パラメータ（Parrish & Prausnitz 1972, 1-shell）：

- $a = 0.3834\,\text{Å},\; \sigma = 3.1650\,\text{Å},\; \varepsilon / k_B = 154.54\,\mathrm{K}$
- ケージ半径・配位数: $R_{12} = 3.95\,\text{Å}\,(z_{12} = 20),\; R_{14} = 4.30\,\text{Å}\,(z_{14} = 24)$

---

## 5. 計算アルゴリズム

与えられた $(T, P)$（ただし $T_{\mathrm{ice}} < T < T_{\mathrm{diss}}(P)$）に対して：

1. 各ケージ $i \in \{12, 14\}$ の配置自由エネルギー $f_i(T)$ を LJD 積分（式 14）で計算する。
2. $\Delta\mu_w^{\beta - L}(T, P)$ を式 (18) で計算する。
3. PR-EOS（式 16, 17）から $f_g^V(T, P)$ を求め、式 (15) で $\mu_g^V(T, P)$ を得る。
4. **ガスリッチ境界（上限組成）**: 式 (12) より $\theta_i^{\max},\; r_{\max}$ を直接計算する。
5. **水リッチ境界（下限組成）**: $\Delta\mu_w^{\beta - L}(T, P) + \Delta\mu_w^H(T, \mu_g^V) \le 0$ であることを確認し、式 (9) の単調減少関数を二分法／Brent 法で解いて $\mu_g^{\min}$ を求め、式 (10) より $\theta_i^{\min},\; r_{\min}$ を計算する。
6. （参考）分解温度 $T_{\mathrm{diss}}(P)$ は、残差 $\Delta\mu_w^{\beta - L}(T, P) + \Delta\mu_w^H(T, \mu_g^V(T, P)) = 0$ を $T$ について Brent 法で解くことで得られる。

---

## 6. 近似の補足と混合ガスへの拡張の見通し

- **水への溶解度・水蒸気の無視**: 50 atm・275 K 付近でのメタンの水への溶解モル分率は $x_g^L \sim 10^{-3}$ 程度（$-RT\ln(1 - x_g^L) \approx 2\text{–}3\,\mathrm{J/mol}$、分解温度への影響は $0.05\,\mathrm{K}$ 未満）、気相中の水蒸気モル分率は $y_w^V \approx P_w^{\mathrm{sat}}/P \sim 10^{-4}$ であり、本近似の精度は十分高い。
- **混合ガス（多成分）への拡張**: ゲストが $M$ 成分になった場合、単成分の $\mu_g$ はベクトル $\boldsymbol{\mu}_g = (\mu_{g,1}, \dots, \mu_{g,M})$ となり、式 (3) は $\Delta\mu_w^H = -RT \sum_i \alpha_i \ln\!\left(1 + \sum_{k=1}^M e^{\beta(\mu_{g,k} - f_{i,k})}\right)$ へと拡張される。ガスリッチ境界では気相組成 $\boldsymbol{y}$ から $\mu_{g,k}^V(T, P, \boldsymbol{y})$ が決まり、水リッチ境界では液相水との平衡条件 $\mu_w^H(\boldsymbol{\mu}_g) = \mu_w^L$ と各成分の物質収支（あるいは全組成比）を組み合わせて平衡組成（超平面の共通接点）を決定する問題に一般化される。

---

## 7. 計算結果と相図（メタンハイドレート sI、$P = 50\,\mathrm{atm}$）

[coexistence1.py](coexistence1.py) により、メタンハイドレート（構造 sI、Parrish & Prausnitz 1972 の 1-shell Kihara-LJD パラメータ＋Peng–Robinson 状態方程式）について $P = 50.0\,\mathrm{atm}$ ($5.0663\,\mathrm{MPa}$) における単相組成幅を計算・作図した。

```bash
python coexistence1.py -p 50 --plot coexistence1_ch4_50atm.png
```

![メタンハイドレート（sI）50 atm における単相組成幅とケージ占有率](coexistence1_ch4_50atm.png)

### 数値結果サマリー

- 分解温度: $T_{\mathrm{diss}} = 279.584\,\mathrm{K}$ ($6.434\,^\circ\mathrm{C}$)
- 化学量論上限（全ケージ完全占有）: $r_{\mathrm{stoich}} = 8/46 = 0.173913$ ($n_H = 5.750$)

| $T\,[\mathrm{K}]$ | $T\,[{}^\circ\mathrm{C}]$ | $f_{\min}\,[\mathrm{MPa}]$ | $f_V\,[\mathrm{MPa}]$ | $\theta_{12}^{\min}$ | $\theta_{14}^{\min}$ | $r_{\min}$ ($n_{H,\max}$) | $\theta_{12}^{\max}$ | $\theta_{14}^{\max}$ | $r_{\max}$ ($n_{H,\min}$) | $\Delta r = r_{\max} - r_{\min}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 273.15 | 0.00 | 2.5399 | 4.3840 | 0.8763 | 0.9740 | 0.16514 (6.055) | 0.9244 | 0.9848 | 0.16864 (5.930) | 0.003497 |
| 274.00 | 0.85 | 2.7361 | 4.3906 | 0.8806 | 0.9750 | 0.16546 (6.044) | 0.9221 | 0.9843 | 0.16847 (5.936) | 0.003015 |
| 275.00 | 1.85 | 2.9854 | 4.3982 | 0.8854 | 0.9761 | 0.16582 (6.031) | 0.9193 | 0.9837 | 0.16827 (5.943) | 0.002456 |
| 276.00 | 2.85 | 3.2562 | 4.4057 | 0.8901 | 0.9772 | 0.16616 (6.018) | 0.9164 | 0.9830 | 0.16806 (5.950) | 0.001906 |
| 277.00 | 3.85 | 3.5503 | 4.4131 | 0.8946 | 0.9782 | 0.16649 (6.006) | 0.9135 | 0.9824 | 0.16785 (5.958) | 0.001364 |
| 278.00 | 4.85 | 3.8695 | 4.4204 | 0.8990 | 0.9792 | 0.16680 (5.995) | 0.9104 | 0.9817 | 0.16764 (5.965) | 0.000831 |
| 279.00 | 5.85 | 4.2160 | 4.4276 | 0.9032 | 0.9801 | 0.16711 (5.984) | 0.9074 | 0.9810 | 0.16741 (5.973) | 0.000304 |
| 279.58 | 6.43 | 4.4318 | 4.4318 | 0.9055 | 0.9806 | 0.16728 (5.978) | 0.9055 | 0.9806 | 0.16728 (5.978) | 0.000000 |

### 結果の考察

1. **相図のくさび形（パネル a）**: 温度が上がると、液相水に打ち勝つために必要な有効フガシティー $f_{\min}$ が急増するため水リッチ下限 $r_{\min}$ は単調増加する。一方、ガスリッチ上限 $r_{\max}$ は固定圧 $50\,\mathrm{atm}$ の下で温度上昇に伴う Langmuir 定数の低下により単調減少する。両者は分解温度 $T_{\mathrm{diss}} = 279.58\,\mathrm{K}$ で交差し、単相領域（緑）はくさび形に閉じる。
2. **ケージ別の寄与（パネル b）**: 氷点 $273.15\,\mathrm{K}$ において、大ケージ（$5^{12}6^2$）の占有率は $0.974\text{–}0.985$ とほぼ飽和に近い狭い幅にとどまるのに対し、小ケージ（$5^{12}$）の占有率は $0.876\text{–}0.924$ と約 $4.8$ ポイント変化する。単相水和物の非化学量論的な組成幅（水和数にして $6.055 \to 5.930$）の主要因は小ケージ占有率の変化にある。
