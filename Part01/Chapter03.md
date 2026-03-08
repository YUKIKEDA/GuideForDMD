# 第3章 最小限の数学的準備

DMDのアルゴリズムを理解し、正しく適用するためには、いくつかの数学的概念が必要です。本章では、**ベクトル空間・線形写像**、**固有値・固有ベクトル**、**特異値分解（SVD）**、**線形常微分方程式と指数行列**を復習します。すでに学んだ内容は軽く確認する程度にし、DMDとの接点を意識して解説します。

---

## 3.1 ベクトル空間と線形写像

### 3.1.1 ベクトル空間

**ベクトル空間** $V$ とは、次の性質を満たす集合です。

- ベクトルの和 $\mathbf{u} + \mathbf{v}$ が定義され、$V$ に属する
- スカラー倍 $c \mathbf{u}$ が定義され、$V$ に属する
- 零ベクトル $\mathbf{0}$ が存在する
- 結合法則、交換法則、分配法則が成り立つ

DMDの文脈では、状態ベクトル $\mathbf{x} \in \mathbb{R}^n$ や $\mathbb{C}^n$ が、ある力学系の状態空間 $V$ の元とみなされます。

### 3.1.2 線形写像と行列

写像 $L: V \to W$ が**線形**であるとは、任意のベクトル $\mathbf{u}, \mathbf{v}$ とスカラー $c$ に対し、

$$L(\mathbf{u} + \mathbf{v}) = L(\mathbf{u}) + L(\mathbf{v}), \quad L(c\mathbf{u}) = c\,L(\mathbf{u})$$

が成り立つことをいいます。

有限次元では、線形写像は**行列**で表現されます。$L: \mathbb{R}^n \to \mathbb{R}^m$ は $m \times n$ 行列 $A$ により $\mathbf{y} = A \mathbf{x}$ と書けます。

**DMDとの関係**：DMDは、時刻 $t_k$ から $t_{k+1}$ への状態の変化を**線形写像** $A$ で近似します。すなわち $\mathbf{x}_{k+1} \approx A \mathbf{x}_k$ となる行列 $A$ をデータから推定します。

### 3.1.3 基底と次元

ベクトル空間 $V$ の**基底**とは、$V$ の任意の元がそれらの線形結合で一意に表せる、一次独立なベクトルの組です。基底の個数が**次元** $\dim V$ です。

DMDモード $\boldsymbol{\phi}_1, \ldots, \boldsymbol{\phi}_r$ は、状態空間の（部分的な）基底をなすと解釈できます。データをこれらのモードの線形結合で近似するのです。

### 3.1.4 内積とノルム

$\mathbb{R}^n$ における標準内積は

$$\langle \mathbf{u}, \mathbf{v} \rangle = \mathbf{u}^\top \mathbf{v} = \sum_{i=1}^n u_i v_i$$

です。**ノルム**は $\|\mathbf{u}\| = \sqrt{\langle \mathbf{u}, \mathbf{u} \rangle}$ で定義されます。

複素ベクトルの場合は $\langle \mathbf{u}, \mathbf{v} \rangle = \mathbf{u}^* \mathbf{v}$（$*$ は共役転置）を用います。DMDでは実データを扱うことが多いですが、固有値・固有ベクトルは複素数になることがあります。

---

## 3.2 固有値・固有ベクトルの復習

### 3.2.1 定義

$n \times n$ 行列 $A$ に対し、ゼロでないベクトル $\boldsymbol{\phi}$ とスカラー $\lambda$ が

$$A \boldsymbol{\phi} = \lambda \boldsymbol{\phi}$$

を満たすとき、$\lambda$ を**固有値**、$\boldsymbol{\phi}$ を**固有ベクトル**といいます。固有ベクトルは、$A$ による変換で「向きが変わらず、長さが $\lambda$ 倍」になる方向を表します。

### 3.2.2 固有値方程式

固有値は**特性方程式** $\det(A - \lambda I) = 0$ の解です。$n$ 次正方行列には（重複を込めて）$n$ 個の固有値が存在します。実行列でも固有値は複素数のことがあり、その場合に対応する固有ベクトルも複素ベクトルになります。

### 3.2.3 固有値の物理的意味（DMDとの接点）

力学系 $\mathbf{x}_{k+1} = A \mathbf{x}_k$ を考えます。初期状態が固有ベクトル $\boldsymbol{\phi}$ のとき、$\mathbf{x}_0 = \boldsymbol{\phi}$ なら

$$\mathbf{x}_k = A^k \boldsymbol{\phi} = \lambda^k \boldsymbol{\phi}$$

です。したがって：

| 固有値 $\lambda$ | 挙動    |
| ---------------- | ------- |
| $                | \lambda | < 1$ | 減衰 
| $                | \lambda | = 1$ | 持続（振動または定常） 
| $                | \lambda | > 1$ | 成長 

複素固有値 $\lambda = r e^{i\theta}$ のとき、$r$ が成長・減衰を、$\theta$ が**振動の位相**を決めます。

### 3.2.4 行列の対角化（復習）

$n \times n$ 行列 $A$ が $n$ 個の一次独立な固有ベクトル $\boldsymbol{\phi}_1, \ldots, \boldsymbol{\phi}_n$ を持つとき、

$$A = \Phi \Lambda \Phi^{-1}$$

と対角化できます。ここで $\Phi = [\boldsymbol{\phi}_1 \cdots \boldsymbol{\phi}_n]$、$\Lambda = \mathrm{diag}(\lambda_1, \ldots, \lambda_n)$ です。

任意の初期ベクトル $\mathbf{x}_0 = \sum_j b_j \boldsymbol{\phi}_j$ に対する解は

$$\mathbf{x}_k = A^k \mathbf{x}_0 = \sum_j b_j \lambda_j^k \boldsymbol{\phi}_j$$

となります。**DMDの再構成式**はこの形と対応しています。

### 3.2.5 スペクトルとスペクトル半径

行列 $A$ の**スペクトル** $\sigma(A)$ は、$A$ の固有値全体の集合です。**スペクトル半径**は $\rho(A) = \max\{|\lambda| : \lambda \in \sigma(A)\}$ で、$A^k$ の長期的な増大・減衰を特徴づけます。

---

## 3.3 特異値分解（SVD）入門

### 3.3.1 SVDの定理

任意の $m \times n$ 実行列 $A$ は、

$$A = U \Sigma V^\top$$

の形に分解できます。ここで：

- $U$：$m \times m$ の直交行列（$U^\top U = I$）
- $V$：$n \times n$ の直交行列（$V^\top V = I$）
- $\Sigma$：$m \times n$ の「準対角」行列で、対角成分に $\sigma_1 \ge \sigma_2 \ge \cdots \ge \sigma_{\min(m,n)} \ge 0$ が並ぶ（**特異値**）

複素行列の場合は $U \Sigma V^*$（$*$ は共役転置）となります。

### 3.3.2 特異値の意味

$A \boldsymbol{v}_j = \sigma_j \boldsymbol{u}_j$、$A^\top \boldsymbol{u}_j = \sigma_j \boldsymbol{v}_j$ が成り立ちます。すなわち：

- $\boldsymbol{v}_j$（$V$ の列）：入力空間の正規直交基底
- $\boldsymbol{u}_j$（$U$ の列）：出力空間の正規直交基底
- $\sigma_j$：その方向での「伸び」の大きさ

$\sigma_1 \ge \sigma_2 \ge \cdots$ なので、最初の数個の特異値・特異ベクトルが、行列の主要な情報を担います。

### 3.3.3 低ランク近似

ランク $r$ の近似を

$$A \approx A_r = U_r \Sigma_r V_r^\top$$

とします。$U_r, \Sigma_r, V_r$ は最初の $r$ 個の特異値・特異ベクトルからなる部分行列です。このとき、Frobenius ノルムの意味で

$$\|A - A_r\|_F^2 = \sum_{j > r} \sigma_j^2$$

となり、**最良の低ランク近似**を与えます。

**DMDとの関係**：DMDアルゴリズムでは、スナップショット行列に対して SVD を適用し、ノイズや冗長な成分を抑えつつ、重要な部分空間に射影します。これにより数値安定性が向上します。

### 3.3.4 ムーア・ペンローズ擬似逆行列

$A = U \Sigma V^\top$ の SVD を用いると、**擬似逆行列**は

$$A^\dagger = V \Sigma^\dagger U^\top$$

で与えられます。$\Sigma^\dagger$ は $\Sigma$ の非零対角成分を逆数にしたものです。$A$ がフルランクでない場合でも、最小二乗解 $\boldsymbol{x} = A^\dagger \boldsymbol{b}$ が定義できます。

DMDでは、$\mathbf{x}_{k+1} \approx A \mathbf{x}_k$ となる $A$ を求める際、擬似逆行列を用いた最小二乗法が使われます。

### 3.3.5 SVDの計算コストと実用

$m \times n$ 行列のフル SVD は $O(\min(m,n)^2 \cdot \max(m,n))$ 程度の計算量です。大規模な場合は、上位 $r$ 個の特異値・特異ベクトルのみを求める** truncated SVD** や、ランダム射影を用いた近似 SVD が使われます（第11章参照）。

---

## 3.4 線形常微分方程式と指数行列

### 3.4.1 線形ODE

連続時間の線形常微分方程式

$$\frac{d\mathbf{x}}{dt} = A \mathbf{x}$$

を考えます。$A$ は $n \times n$ 定数行列、$\mathbf{x}(t) \in \mathbb{R}^n$ です。

初期値 $\mathbf{x}(0) = \mathbf{x}_0$ に対する解は

$$\mathbf{x}(t) = e^{At} \mathbf{x}_0$$

で与えられます。ここで $e^{At}$ は**行列の指数関数**です。

### 3.4.2 行列の指数関数の定義

$$e^{At} = I + At + \frac{(At)^2}{2!} + \frac{(At)^3}{3!} + \cdots$$

この級数は任意の $A$ に対して収束します。

$A$ が対角化可能なとき、$A = \Phi \Lambda \Phi^{-1}$ とすれば

$$e^{At} = \Phi \, e^{\Lambda t} \, \Phi^{-1}, \quad e^{\Lambda t} = \mathrm{diag}(e^{\lambda_1 t}, \ldots, e^{\lambda_n t})$$

となります。したがって、初期状態 $\mathbf{x}_0 = \sum_j b_j \boldsymbol{\phi}_j$ に対して

$$\mathbf{x}(t) = \sum_j b_j \, e^{\lambda_j t} \, \boldsymbol{\phi}_j$$

です。

### 3.4.3 固有値と解の挙動（連続時間）

$\lambda_j = \mu_j + i\omega_j$（$\mu_j$：実部、$\omega_j$：虚部）と書くと、$e^{\lambda_j t} = e^{\mu_j t} e^{i\omega_j t}$ です。

| 固有値 $\lambda$           | 挙動           |
| -------------------------- | -------------- |
| $\mathrm{Re}(\lambda) < 0$ | 減衰（安定）   |
| $\mathrm{Re}(\lambda) = 0$ | 振動または定常 |
| $\mathrm{Re}(\lambda) > 0$ | 成長（不安定） |

$\omega_j \neq 0$ のとき、$e^{i\omega_j t}$ により角周波数 $\omega_j$ の振動が生じます。

### 3.4.4 離散時間と連続時間の対応（DMDの核心）

DMDは**離散時間**の関係 $\mathbf{x}_{k+1} = A \mathbf{x}_k$ から出発します。サンプリング間隔を $\Delta t$ とすると、

$$\mathbf{x}_{k+1} \approx e^{A_c \Delta t} \mathbf{x}_k$$

と書けます。ここで $A_c$ は連続時間の係数行列です。

DMDで得られる離散固有値 $\lambda_j$ と、連続時間の指数 $\omega_j$ の関係は

$$\lambda_j = e^{\omega_j \Delta t} \quad \Leftrightarrow \quad \omega_j = \frac{\log \lambda_j}{\Delta t}$$

です。$\omega_j = \mu_j + i\nu_j$ とおくと：

- $\mu_j = \frac{1}{\Delta t} \log |\lambda_j|$：成長率（$|\lambda_j|>1$ で正、$|\lambda_j|<1$ で負）
- $\nu_j = \frac{1}{\Delta t} \arg \lambda_j$：角周波数（ rad/単位時間）

したがって、DMDの離散出力から、連続系の**周波数**と**減衰・成長率**が復元されます。

### 3.4.5 オイラーの公式

複素指数では $e^{i\theta} = \cos\theta + i\sin\theta$ が成り立ちます。$\lambda = r e^{i\theta}$ のとき、

$$\lambda^k = r^k (\cos(k\theta) + i\sin(k\theta))$$

となり、$r$ が振幅の変化（成長・減衰）、$\theta$ が1ステップあたりの位相変化（したがって周波数）を決めます。

---

## 章末のまとめ

- **ベクトル空間と線形写像**：DMDは時刻間の変化を線形写像で近似する。状態ベクトルはベクトル空間の元とみなせる。
- **固有値・固有ベクトル**：行列 $A$ の固有値は成長・減衰を、固有ベクトルはモードの空間パターンを表す。DMDの再構成式は固有分解に基づく。
- **特異値分解（SVD）**：任意の行列を $U \Sigma V^\top$ に分解する。DMDではデータ行列の SVD により低ランク近似と数値安定化を行う。擬似逆行列も SVD で構成する。
- **線形ODEと指数行列**：$\dot{\mathbf{x}} = A\mathbf{x}$ の解は $e^{At}\mathbf{x}_0$。離散DMDの固有値 $\lambda$ から、連続時間の $\omega = \log\lambda/\Delta t$ により周波数・減衰率が得られる。

次章（第4章）では、これらの数学を駆使して、**標準DMDアルゴリズム**を導出し、具体的な手順を学びます。
