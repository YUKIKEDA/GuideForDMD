# 第4章 標準DMDアルゴリズム（Exact DMD）

第3章で学んだ線形代数とSVDの知識を用いて、**標準DMD（Exact DMD）**のアルゴリズムを導出します。問題設定から始め、ステップバイステップで手順を明らかにし、得られる固有値・固有モードの物理的意味と解釈を説明します。

---

## 4.1 問題設定と記法

### 4.1.1 入力データ

時系列の**スナップショット**列

$$\mathbf{x}_0, \, \mathbf{x}_1, \, \mathbf{x}_2, \, \ldots, \, \mathbf{x}_m$$

が与えられたとします。ここで：

- 各 $\mathbf{x}_k \in \mathbb{R}^n$（または $\mathbb{C}^n$）は、時刻 $t_k$ における状態ベクトル
- $n$：状態の次元（空間格子点数、センサー数など）
- $m+1$：スナップショットの総数
- サンプリング間隔 $\Delta t = t_{k+1} - t_k$ は一定と仮定（多くの実装で共通）

### 4.1.2 スナップショット行列

次のように**データ行列**を定義します。

$$X = \begin{bmatrix} \mathbf{x}_0 & \mathbf{x}_1 & \cdots & \mathbf{x}_{m-1} \end{bmatrix}, \quad X' = \begin{bmatrix} \mathbf{x}_1 & \mathbf{x}_2 & \cdots & \mathbf{x}_{m} \end{bmatrix}$$

- $X$：$n \times m$ 行列（最初の $m$ 個のスナップショット）
- $X'$：$n \times m$ 行列（1ステップずれた $m$ 個のスナップショット）

$X'$ の各列は、$X$ の対応する列の「次の時刻」の値です。すなわち

$$X' = \begin{bmatrix} \mathbf{x}_1 & \mathbf{x}_2 & \cdots & \mathbf{x}_m \end{bmatrix}, \quad X  = \begin{bmatrix} \mathbf{x}_0 & \mathbf{x}_1 & \cdots & \mathbf{x}_{m-1} \end{bmatrix}$$

で、$X'$ の $j$ 列目は $X$ の $j$ 列目の1ステップ後です。

### 4.1.3 記号一覧

| 記号                  | 意味                                   |
| --------------------- | -------------------------------------- |
| $n$                   | 状態空間の次元                         |
| $m$                   | スナップショットペアの数（$X$ の列数） |
| $r$                   | 縮約ランク（保持する特異値・モード数） |
| $A$                   | 推定する線形写像（$n \times n$）       |
| $\tilde{A}$           | 縮約空間上の線形写像（$r \times r$）   |
| $\lambda_j$           | DMD固有値（離散時間）                  |
| $\boldsymbol{\phi}_j$ | DMDモード（空間パターン）              |
| $b_j$                 | 各モードの振幅（初期条件から決定）     |

---

## 4.2 基本アイデア：線形写像の推定

### 4.2.1 核心となる仮定

DMDの基本仮定は、隣接する時刻の状態が**線形写像** $A$ によって結ばれている、とみなすことです：

$$\mathbf{x}_{k+1} = A \mathbf{x}_k \quad (k = 0, 1, \ldots, m-1)$$

行列の形で書けば、

$$X' = A X$$

です。

### 4.2.2 最小二乗問題としての定式化

一般には $X' = A X$ を**厳密に**満たす $A$ は存在しない（データにノイズがある、真の dynamics が非線形など）ため、**最小二乗法**で $A$ を推定します：

$$\min_A \|X' - A X\|_F^2$$

Frobenius ノルムの意味で、$A X$ が $X'$ を最もよく近似する行列 $A$ を求めます。

### 4.2.3 最良近似の解

この最小二乗問題の解は、$X$ がフルランクのとき

$$A = X' X^\dagger$$

で与えられます。ここで $X^\dagger$ は $X$ の**ムーア・ペンローズ擬似逆行列**です。$X$ がフル列ランク（$\mathrm{rank}\,X = m$）なら $X^\dagger = (X^\top X)^{-1} X^\top$ です。

$n \gg m$ の場合、$A$ は $n \times n$ と巨大になり、その固有値・固有ベクトルを直接計算するのは現実的ではありません。そこで、**SVD を用いた縮約**を行い、本質的な部分空間のみで $A$ を扱います。

---

## 4.3 アルゴリズムの導出（ステップバイステップ）

### 4.3.1  Step 1：スナップショット行列の SVD

$X$ の特異値分解を行います：

$$X = U \Sigma V^*$$

- $U \in \mathbb{R}^{n \times r}$ または $n \times \min(n,m)$：左特異ベクトル
- $\Sigma$：特異値 $\sigma_1 \ge \sigma_2 \ge \cdots \ge 0$ の対角行列
- $V$：右特異ベクトル

**ランク $r$ への縮約**：ノイズ低減や計算削減のため、上位 $r$ 個の特異値のみを残し、

$$X \approx U_r \Sigma_r V_r^*$$

とします。$U_r$ は $n \times r$、$\Sigma_r$ は $r \times r$、$V_r$ は $m \times r$ です。

### 4.3.2 Step 2：縮約空間への射影

$A = X' X^\dagger$ に $X^\dagger = V_r \Sigma_r^{-1} U_r^*$ を代入すると、

$$A = X' V_r \Sigma_r^{-1} U_r^*$$

です。$r$ 次元の縮約空間（$U_r$ の列張る空間）への射影行列は $U_r^*$ なので、$A$ をこの空間に制限した行列 $\tilde{A}$ は

$$\tilde{A} = U_r^* A U_r = U_r^* X' V_r \Sigma_r^{-1}$$

と求められます。$\tilde{A}$ は $r \times r$ の小さな行列です。

### 4.3.3 Step 3：縮約行列の固有値分解

$\tilde{A}$ の固有値分解を計算します：

$$\tilde{A} \mathbf{w}_j = \lambda_j \mathbf{w}_j$$

- $\lambda_j$：DMD固有値
- $\mathbf{w}_j \in \mathbb{C}^r$：縮約空間における固有ベクトル

### 4.3.4 Step 4：DMDモードの復元

**Exact DMD** の定義に従い、高次元空間における DMDモード $\boldsymbol{\phi}_j$ は

$$\boldsymbol{\phi}_j = \frac{1}{\lambda_j} X' V_r \Sigma_r^{-1} \mathbf{w}_j$$

で与えられます。これにより、射影の際に生じる誤差を補正した「正確な」モードが得られます。

（古典的な定義では $\boldsymbol{\phi}_j = U_r \mathbf{w}_j$ とする場合もありますが、Tu et al. の Exact DMD では上記を用います。）

### 4.3.5 Step 5：振幅の決定

初期状態 $\mathbf{x}_0$ を DMDモードの線形結合で近似します：

$$\mathbf{x}_0 \approx \sum_{j=1}^{r} b_j \boldsymbol{\phi}_j = \Phi \mathbf{b}$$

$\Phi = [\boldsymbol{\phi}_1 \cdots \boldsymbol{\phi}_r]$ とおくと、最小二乗解として

$$\mathbf{b} = \Phi^\dagger \mathbf{x}_0$$

または、$\Phi$ が列フルランクでない場合のために、$\mathbf{b} = (\Phi^* \Phi)^{-1} \Phi^* \mathbf{x}_0$ などを用います。実装上は、$V \Sigma^{-1} W$ の形で陽に求まる場合もあります（$W = [\mathbf{w}_1 \cdots \mathbf{w}_r]$）。

### 4.3.6 アルゴリズムの疑似コード

```text
入力: スナップショット X, X', 縮約ランク r
  1. X の SVD: X = U Σ V*  （上位 r 個を保持 → Ur, Σr, Vr）
  2. Ã = Ur* X' Vr Σr^{-1}
  3. Ã の固有値分解: Ã wj = λj wj
  4. DMDモード: φj = (1/λj) X' Vr Σr^{-1} wj
  5. 振幅 b を x0 ≈ Φ b から最小二乗で決定
出力: 固有値 λj, モード φj, 振幅 bj
```

### 4.3.7 再構成式

得られた DMD の結果を用い、時刻 $t_k = k \Delta t$ における状態の近似は

$$\mathbf{x}_k \approx \sum_{j=1}^{r} b_j \, \lambda_j^k \, \boldsymbol{\phi}_j$$

です。連続時間 $t$ に対応させる場合は、$\lambda_j = e^{\omega_j \Delta t}$ より

$$\mathbf{x}(t) \approx \sum_{j=1}^{r} b_j \, \boldsymbol{\phi}_j \, e^{\omega_j t}, \quad \omega_j = \frac{\log \lambda_j}{\Delta t}$$

となります。

---

## 4.4 DMDの固有値・固有モードの物理的意味

### 4.4.1 固有値 $\lambda_j$ の意味

離散時間の関係 $\mathbf{x}_{k+1} = A \mathbf{x}_k$ において、$\lambda_j$ は「1ステップあたりのモード $j$ の変化率」を表します。

| $\lambda_j$ の性質 | 物理的意味 |
| ------------------ | ---------- |
| $\lvert\lambda_j\rvert < 1$ | 減衰モード：時間とともに振幅が減少 |
| $\lvert\lambda_j\rvert = 1$ | 持続モード：振幅が一定（振動または定常） |
| $\lvert\lambda_j\rvert > 1$ | 成長モード：時間とともに振幅が増大 |
| $\lambda_j \in \mathbb{R}^+$ | 単調な増減（振動なし） |
| $\lambda_j \in \mathbb{C}$ | 振動成分を持つ（複素共役対で現れる） |

### 4.4.2 固有モード $\boldsymbol{\phi}_j$ の意味

$\boldsymbol{\phi}_j$ は**空間パターン**です。流れ場であれば流速の空間分布、振動系であれば変位のモード形状に対応します。

- 各成分が空間位置ごとの寄与を表す
- 複素数の場合、絶対値が振幅、偏角が位相を表す（空間的に位相のずれた振動）
- 複素共役な固有値対に対応するモードも互いに共役であり、実データの実部を取れば実の空間パターンが得られる

### 4.4.3 振幅 $b_j$ の意味

$b_j$ は、初期状態が DMDモードの線形結合で近似される際の**係数**です。

- $|b_j|$ が大きいモードほど、データにおける寄与が大きい
- エネルギー的に重要なモードの同定に使える
- ノルムの定義（例：L2ノルム）により値は変わるため、比較する際は同一の規格化に揃える

### 4.4.4 モードの直交性

一般に、DMDモード同士は**直交しない**ことがあります（$A$ が正規行列でない限り）。そのため、モード間のエネルギーの分配の解釈には注意が必要です。一方で、各モードは独立した動的挙動（周波数・減衰率）を持ち、物理的な解釈には有用です。

---

## 4.5 周波数と減衰率の解釈

### 4.5.1 離散固有値から連続指数へ

サンプリング間隔 $\Delta t$ が既知のとき、離散固有値 $\lambda_j$ と連続時間の指数 $\omega_j$ の関係は

$$\lambda_j = e^{\omega_j \Delta t} \quad \Rightarrow \quad \omega_j = \frac{\log \lambda_j}{\Delta t}$$

です。$\omega_j = \mu_j + i \nu_j$（$\mu_j, \nu_j \in \mathbb{R}$）とおくと：

$$\mu_j = \frac{\ln |\lambda_j|}{\Delta t}, \quad \nu_j = \frac{\arg \lambda_j}{\Delta t}$$

### 4.5.2 成長率・減衰率 $\mu_j$

$$\mu_j = \frac{1}{\Delta t} \ln |\lambda_j|$$

| $     | \lambda_j | $    | $\mu_j$ | 意味 |
| ----- | --------- | ---- | ------- | ---- |
| $< 1$ | 負        | 減衰 |         |      |
| $= 1$ | 0         | 中立 |         |      |
| $> 1$ | 正        | 成長 |         |      |

単位は [1/時間] です。たとえば $\mu_j = -0.1\,\mathrm{s}^{-1}$ なら、時定数 $1/|\mu_j| = 10\,\mathrm{s}$ で減衰します。

### 4.5.3 角周波数 $\nu_j$ と振動周波数

$$\nu_j = \frac{\arg \lambda_j}{\Delta t}$$

$\arg \lambda_j$ はラジアンで、1ステップあたりの位相変化です。振動周波数 $f_j$（Hz）は

$$f_j = \frac{\nu_j}{2\pi} = \frac{\arg \lambda_j}{2\pi \Delta t}$$

です。$\lambda_j$ が実数で正のときは $\arg \lambda_j = 0$ であり、振動成分はありません。

### 4.5.4 解釈の例

複素固有値 $\lambda_j = 0.9 \, e^{i \cdot 0.5}$、$\Delta t = 0.01\,\mathrm{s}$ の場合：

- $|\lambda_j| = 0.9$ → $\mu_j = \ln(0.9)/0.01 \approx -10.5\,\mathrm{s}^{-1}$（減衰）
- $\arg \lambda_j = 0.5\,\mathrm{rad}$ → $\nu_j = 0.5/0.01 = 50\,\mathrm{rad/s}$
- $f_j = 50/(2\pi) \approx 7.96\,\mathrm{Hz}$

このモードは約 8 Hz で振動しつつ、時定数約 0.1 s で減衰する成分であると解釈できます。

### 4.5.5 周波数・減衰率の可視化

実務では、次のような可視化がよく使われます。

1. **スペクトル図**：横軸に周波数 $f_j$、縦軸に振幅 $|b_j|$ またはエネルギー
2. **$\lambda$ 平面プロット**：複素平面上に固有値をプロット。単位円の内側＝減衰、外側＝成長
3. **成長率–周波数プロット**：$(\nu_j, \mu_j)$ をプロットし、重要なモードを特定

---

## 章末のまとめ

- **問題設定**：スナップショット列から $X, X'$ を構成し、$\mathbf{x}_{k+1} = A \mathbf{x}_k$ を仮定する。
- **基本アイデア**：$A = X' X^\dagger$ の最小二乗推定。SVD により低ランク近似と数値安定化を行う。
- **アルゴリズム**：SVD → 縮約行列 $\tilde{A}$ の固有値分解 → DMDモードの復元（Exact DMD）→ 振幅の決定。
- **物理的意味**：$\lambda_j$ は成長・減衰、$\boldsymbol{\phi}_j$ は空間パターン、$b_j$ は寄与度。
- **周波数・減衰率**：$\omega_j = \log\lambda_j/\Delta t$ から $\mu_j$（成長率）と $\nu_j$（角周波数）が得られる。

次章（第5章）では、このアルゴリズムの**実装**（Python、MATLAB 等）と、数値的な注意点について学びます。
