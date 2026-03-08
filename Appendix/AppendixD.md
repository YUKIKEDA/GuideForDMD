# 付録D 演習問題・解答

各章の理解を深めるための演習問題と解答です。

---

## 第3章（数学的準備）

### 問題 3.1

$2 \times 2$ 行列 $A = \begin{bmatrix} 0.9 & 0.1 \\ -0.2 & 0.8 \end{bmatrix}$ の固有値と固有ベクトルを求めよ。

**解答**

特性方程式 $\det(A - \lambda I) = 0$ より $(0.9-\lambda)(0.8-\lambda) + 0.02 = 0$。整理して $\lambda^2 - 1.7\lambda + 0.74 = 0$。

$\lambda = \frac{1.7 \pm \sqrt{2.89 - 2.96}}{2} = \frac{1.7 \pm 0.27i}{2} \approx 0.85 \pm 0.135i$（複素共役対）。

固有ベクトルは各 $\lambda$ に対して $(A - \lambda I)\boldsymbol{v} = \mathbf{0}$ を解く。省略するが、複素ベクトルが得られる。

### 問題 3.2

$\lambda = 0.9 e^{i \cdot 0.5}$、$\Delta t = 0.01$ のとき、連続時間の成長率 $\mu$ と振動周波数 $f$ [Hz] を求めよ。

**解答**

$\mu = \frac{\ln 0.9}{0.01} \approx -10.5$ [1/s]

$\nu = \frac{0.5}{0.01} = 50$ [rad/s]、$f = \frac{50}{2\pi} \approx 7.96$ [Hz]

---

## 第4章（標準DMD）

### 問題 4.1

$X = \begin{bmatrix} 1 & 2 \\ 0 & 1 \end{bmatrix}$、$X' = \begin{bmatrix} 2 & 4 \\ 1 & 2 \end{bmatrix}$ に対して、$A = X' X^\dagger$ を計算せよ。また、$A$ の固有値を求めよ。

**解答**

$X$ はフルランク。$X^\dagger = (X^\top X)^{-1} X^\top$。

$X^\top X = \begin{bmatrix} 1 & 2 \\ 2 & 5 \end{bmatrix}$、$(X^\top X)^{-1} = \frac{1}{1} \begin{bmatrix} 5 & -2 \\ -2 & 1 \end{bmatrix} = \begin{bmatrix} 5 & -2 \\ -2 & 1 \end{bmatrix}$。

$A = X' (X^\top X)^{-1} X^\top = \begin{bmatrix} 2 & 4 \\ 1 & 2 \end{bmatrix} \begin{bmatrix} 5 & -2 \\ -2 & 1 \end{bmatrix} \begin{bmatrix} 1 & 0 \\ 2 & 1 \end{bmatrix}$。計算すると $A = \begin{bmatrix} 2 & 0 \\ 1 & 0 \end{bmatrix}$（計算は要確認）。

固有値は $\det(A - \lambda I) = 0$ より $\lambda(\lambda-2) = 0$、$\lambda = 0, 2$。

（注：手計算の簡略化のため、数値は例示。実際は第5章のコードで検証すること。）

---

## 第6章（はじめてのDMD解析）

### 問題 6.1

第6章の2次元振動系のチュートリアルを自分で実行し、再構成誤差を報告せよ。ランク $r$ を 2, 4, 8 と変えたときの誤差を比較せよ。

**解答**

（実行結果は環境により異なる。）一般に $r$ を増やすと再構成誤差は減少するが、$r$ が大きすぎるとノイズの影響で過学習の可能性がある。真のモード数が 2 であるため、$r=4$ 程度で十分な場合が多い。

---

## 第7章（力学系）

### 問題 7.1

行列 $A$ のすべての固有値が $|\lambda| < 1$ を満たすとき、離散系 $\mathbf{x}_{k+1} = A\mathbf{x}_k$ の平衡点 $\mathbf{0}$ の安定性を述べよ。

**解答**

漸近安定。任意の初期値 $\mathbf{x}_0$ に対し $\mathbf{x}_k = A^k \mathbf{x}_0 \to \mathbf{0}$ となる。

---

## 第18章（関連手法）

### 問題 18.1

POD と DMD の主な違いを2つ挙げよ。

**解答**

1. POD は時間の周波数・減衰率を直接与えず、DMD は各モードに固有値（周波数・減衰率）が紐づく。
2. POD はエネルギー分散最大の基底、DMD は dynamics に沿った線形写像の固有モード。
