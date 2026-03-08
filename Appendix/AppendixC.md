# 付録C 数式・定理のまとめ

本ガイドで重要な数式と定理をまとめます。

---

## C.1 基本関係

### 線形写像の仮定

$$\mathbf{x}_{k+1} = A \mathbf{x}_k$$

### データ行列

$$X' = A X$$

### 最小二乗解

$$A = X' X^\dagger$$

---

## C.2 SVD と DMD

### 特異値分解

$$X = U \Sigma V^*$$

### 縮約行列

$$\tilde{A} = U_r^* X' V_r \Sigma_r^{-1}$$

### DMD モード（Exact DMD）

$$\boldsymbol{\phi}_j = \frac{1}{\lambda_j} X' V_r \Sigma_r^{-1} \mathbf{w}_j$$

### 再構成

$$\mathbf{x}_k = \sum_j b_j \lambda_j^k \boldsymbol{\phi}_j$$

---

## C.3 離散と連続の対応

$$\lambda_j = e^{\omega_j \Delta t} \quad \Leftrightarrow \quad \omega_j = \frac{\log \lambda_j}{\Delta t}$$

$$\omega_j = \mu_j + i\nu_j$$

$$\mu_j = \frac{\ln|\lambda_j|}{\Delta t}, \quad \nu_j = \frac{\arg\lambda_j}{\Delta t}$$

$$f_j = \frac{\nu_j}{2\pi}$$

---

## C.4 コープマン作用素

$$(\mathcal{K} g)(\mathbf{x}) = g(\mathbf{F}(\mathbf{x}))$$

$$\mathcal{K} \varphi_j = \lambda_j \varphi_j$$

---

## C.5 線形 ODE

$$\frac{d\mathbf{x}}{dt} = A \mathbf{x} \quad \Rightarrow \quad \mathbf{x}(t) = e^{At} \mathbf{x}_0$$

$$e^{At} = \Phi e^{\Lambda t} \Phi^{-1}$$

---

## C.6 ヤコビ行列（平衡点の線形化）

$$J = \frac{\partial \mathbf{F}}{\partial \mathbf{x}}\bigg|_{\mathbf{x}=\mathbf{x}^*}$$

$$\boldsymbol{\xi}_{k+1} \approx J \boldsymbol{\xi}_k$$

---

## C.7 DMDc

$$\mathbf{x}_{k+1} = A \mathbf{x}_k + B \mathbf{u}_k$$

$$X' = [A \; B] \Omega, \quad \Omega = \begin{bmatrix} X \\ U \end{bmatrix}$$

$$[A \; B] = X' \Omega^\dagger$$
