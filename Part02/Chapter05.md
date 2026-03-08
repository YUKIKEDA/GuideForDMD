# 第5章 DMDの実装

第4章で学んだ標準DMDアルゴリズムを、実際にコーディングして動かす方法を説明します。Python（NumPy/SciPy）による実装を中心に、MATLAB・Julia の例と既存ライブラリの紹介、数値的な注意点、最小実行例とデバッグのポイントを扱います。

---

## 5.1 Pythonによる実装（NumPy/SciPy）

### 5.1.1 必要なライブラリ

```python
import numpy as np
from scipy import linalg  # または numpy.linalg
```

- **NumPy**：行列演算、SVD、固有値分解
- **SciPy**：必要に応じて線形代数・最適化（基本的なDMDには NumPy のみで十分）

### 5.1.2 核心部分の実装

第4章のアルゴリズムに従い、Exact DMD を実装します。

```python
def dmd(X, Xprime, r=None, dt=1.0):
    """
    標準DMD（Exact DMD）の実装

    Parameters
    ----------
    X : ndarray, shape (n, m)
        スナップショット行列（最初の m 個）
    Xprime : ndarray, shape (n, m)
        1ステップ先のスナップショット行列
    r : int or None
        縮約ランク。None の場合は min(n, m) - 1 または全特異値を使用
    dt : float
        サンプリング間隔（周波数・減衰率の換算用）

    Returns
    -------
    eigvals : ndarray
        DMD固有値（離散時間）
    modes : ndarray, shape (n, r)
        DMDモード（各列が1モード）
    b : ndarray
        各モードの振幅
    omega : ndarray
        連続時間の指数 omega_j = log(lambda_j) / dt
    """
    n, m = X.shape
    if r is None:
        r = min(n, m) - 1  # 冗長性を避けるため -1 とする場合がある
    r = min(r, min(n, m) - 1)

    # Step 1: SVD of X
    U, Sigma, Vh = np.linalg.svd(X, full_matrices=False)
    U_r = U[:, :r]
    Sigma_r = np.diag(Sigma[:r])
    V_r = Vh[:r, :].T.conj()  # V の列

    # Step 2: 縮約行列 A_tilde
    Sigma_inv = np.diag(1.0 / Sigma[:r])
    A_tilde = (U_r.conj().T) @ Xprime @ V_r @ Sigma_inv

    # Step 3: 固有値分解
    eigvals, W = np.linalg.eig(A_tilde)

    # Step 4: DMDモードの復元（Exact DMD）
    # phi_j = (1/lambda_j) * X' @ V_r @ Sigma_inv @ w_j
    modes = np.zeros((n, r), dtype=complex)
    for j in range(r):
        lam = eigvals[j]
        w_j = W[:, j]
        modes[:, j] = (1.0 / lam) * (Xprime @ V_r @ Sigma_inv @ w_j)

    # Step 5: 振幅 b（x0 ≈ modes @ b）
    x0 = X[:, 0]
    b, _, _, _ = np.linalg.lstsq(modes, x0, rcond=None)

    # 連続時間の指数
    omega = np.log(eigvals) / dt

    return eigvals, modes, b, omega
```

### 5.1.3 再構成関数

得られた DMD の結果から、任意の時刻の状態を再構成します。

```python
def dmd_reconstruct(eigvals, modes, b, k):
    """離散時刻 k における DMD 再構成"""
    return (modes * b) @ (eigvals ** k)

def dmd_reconstruct_continuous(eigvals, modes, b, t, dt):
    """連続時刻 t における DMD 再構成（omega = log(lambda)/dt を使用）"""
    omega = np.log(eigvals) / dt
    return (modes * b) @ np.exp(omega * t)
```

### 5.1.4 クラス化した実装例

再利用しやすくするため、クラスとしてまとめる例です。

```python
class DMD:
    def __init__(self, r=None, dt=1.0):
        self.r = r
        self.dt = dt
        self.eigvals = None
        self.modes = None
        self.b = None
        self.omega = None

    def fit(self, X):
        """スナップショット行列 X (n x (m+1)) から DMD を実行"""
        X_mat = X[:, :-1]
        X_prime = X[:, 1:]
        self.eigvals, self.modes, self.b, self.omega = dmd(
            X_mat, X_prime, r=self.r, dt=self.dt
        )
        return self

    def predict(self, k):
        """離散ステップ k の予測"""
        return dmd_reconstruct(self.eigvals, self.modes, self.b, k)

    @property
    def frequency(self):
        """振動周波数 [Hz]（虚部/2pi）"""
        return np.imag(self.omega) / (2 * np.pi)

    @property
    def growth_rate(self):
        """成長率（実部）"""
        return np.real(self.omega)
```

---

## 5.2 MATLAB・Juliaほか（既存ライブラリ：PyDMD, harvey など）

### 5.2.1 MATLAB による実装

MATLAB では `svd` と `eig` を用いて同様の手順を実装できます。

```matlab
function [eigvals, modes, b, omega] = dmd(X, Xprime, r, dt)
    % X, Xprime: n x m
    [U, S, V] = svd(X, 'econ');
    sigma = diag(S);
    if nargin < 3 || isempty(r)
        r = min(size(X)) - 1;
    end
    r = min(r, length(sigma) - 1);

    Ur = U(:, 1:r);
    Sigma_r = diag(sigma(1:r));
    Vr = V(:, 1:r);

    A_tilde = Ur' * Xprime * Vr / Sigma_r;
    [W, D] = eig(A_tilde);
    eigvals = diag(D);

    % DMD modes (Exact DMD)
    modes = (Xprime * Vr / Sigma_r) * W ./ eigvals.';

    x0 = X(:, 1);
    b = modes \ x0;

    omega = log(eigvals) / dt;
end
```

### 5.2.2 Julia による実装

```julia
using LinearAlgebra

function dmd(X, Xprime; r=nothing, dt=1.0)
    n, m = size(X)
    r = something(r, min(n, m) - 1)
    r = min(r, min(n, m) - 1)

    F = svd(X)
    Ur = F.U[:, 1:r]
    σ = F.S[1:r]
    Vr = F.V[:, 1:r]

    A_tilde = Ur' * Xprime * Vr * Diagonal(1.0 ./ σ)
    F_eig = eigen(A_tilde)
    λ = F_eig.values
    W = F_eig.vectors

    modes = (Xprime * Vr * Diagonal(1.0 ./ σ) * W) .* (1.0 ./ λ)'
    b = modes \ X[:, 1]
    ω = log.(λ) ./ dt

    (eigvals=λ, modes=modes, b=b, omega=ω)
end
```

### 5.2.3 既存ライブラリの活用

実務では、既存のライブラリを使うと実装の手間を省け、検証済みの実装を利用できます。

#### PyDMD（Python）

- **URL**: [https://github.com/mathLab/PyDMD](https://github.com/mathLab/PyDMD)
- **インストール**: `pip install pydmd`
- **特徴**: 標準DMD、OptDMD、DMDc、HODMD など複数の変法をサポート
- **使用例**:

```python
from pydmd import DMD

# スナップショット行列 X: (n, m+1)
dmd = DMD(svd_rank=10)
dmd.fit(X)

# 固有値・モード
eigvals = dmd.eigs
modes = dmd.modes.T  # 各列がモード
```

#### harvey（Python）

- **URL**: [https://github.com/eurika-kaiser/harvey](https://github.com/eurika-kaiser/harvey)
- **特徴**: 流体力学向けの DMD ツールボックス。可視化や HODMD などに対応

#### DMD 用のその他リソース

- **MATLAB**: MathWorks File Exchange などに DMD 実装が多数ある
- **Julia**: `DynamicalSystems.jl`、個別パッケージを検索すると見つかる

---

## 5.3 数値的注意点（ランク、正規化、ノイズ）※理論的詳述は第19章

### 5.3.1 ランク $r$ の選び方

縮約ランク $r$ は、計算コストと再構成精度のトレードオフを決めます。

| 方法                           | 説明                                                            |
| ------------------------------ | --------------------------------------------------------------- |
| **特異値のヒューリスティック** | $\sigma_{r+1} / \sigma_1$ が閾値（例: $10^{-6}$）以下になる $r$ |
| **エルボー法**                 | 特異値の減少が緩やかになる「ひじ」の位置                        |
| **再構成誤差**                 | 目標精度を満たす最小の $r$                                      |
| **物理的先行知識**             | 期待するモード数に基づく指定                                    |

ノイズが強い場合は $r$ を小さくすると安定します。詳細は第19章を参照してください。

### 5.3.2 正規化

- **スナップショットの正規化**: 変数のスケールが大きく異なる場合は、列ごとや変数ごとに正規化を検討
- **モードの正規化**: 可視化や比較の際は、モードを L2 ノルム 1 に正規化すると扱いやすい
- **mean subtraction**: 平均を差し引いてから DMD を行うと、直流成分を別扱いできる（手法によっては必須）

### 5.3.3 ノイズへの対処

- 小さい特異値はノイズに敏感なため、**ランク $r$ を抑える**
- **HODMD**（第10章）: 高次元拡張によりノイズ耐性を向上
- **正則化DMD**（第14章）: 正則化項を導入
- 可能であれば、データの前処理（フィルタ、スムージング）を検討

### 5.3.4 ゼロ固有値・不安定固有値

- $\lambda_j \approx 0$ のモードは数値的に不安定になりうる。必要に応じて除外
- $|\lambda_j| \gg 1$ の成長モードは、長時間の再構成で発散するため、用途に応じて扱いに注意

---

## 5.4 最小実行例とデバッグ

### 5.4.1 最小実行例：2モードの合成データ

既知の線形系からデータを生成し、DMD が正しくモードを復元するか確認します。

```python
import numpy as np
import matplotlib.pyplot as plt

def dmd(X, Xprime, r=None, dt=1.0):
    """上記の dmd 関数（省略）"""
    # ... (5.1.2 の実装)
    pass

# パラメータ
n = 100   # 空間次元
m = 50    # スナップショット数
dt = 0.1

# 真のモード: 2つの振動モード
np.random.seed(42)
phi1 = np.random.randn(n) + 1j * np.random.randn(n)
phi2 = np.random.randn(n) + 1j * np.random.randn(n)
phi1 /= np.linalg.norm(phi1)
phi2 /= np.linalg.norm(phi2)

# 真の固有値: 減衰振動と増幅振動
lam1 = 0.9 * np.exp(1j * 0.5)
lam2 = 1.1 * np.exp(-1j * 0.3)
b_true = np.array([1.0, 0.5])

# 合成データ生成
t = np.arange(m + 1) * dt
X = np.column_stack([
    b_true[0] * phi1 * (lam1 ** k) + b_true[1] * phi2 * (lam2 ** k)
    for k in range(m + 1)
])
X = np.real(X)  # 実部のみ（実データをシミュレート）

# DMD 実行
X_mat = X[:, :-1]
X_prime = X[:, 1:]
eigvals, modes, b, omega = dmd(X_mat, X_prime, r=4, dt=dt)

# 結果の確認
print("推定された固有値:", eigvals[:4])
print("真の固有値     :", np.array([lam1, lam2]))
print("推定された振幅 :", np.abs(b[:4]))
print("真の振幅       :", b_true)

# 再構成誤差
X_recon = np.column_stack([
    (modes * b) @ (eigvals ** k) for k in range(m + 1)
])
X_recon = np.real(X_recon)
err = np.linalg.norm(X - X_recon) / np.linalg.norm(X)
print("再構成相対誤差 :", err)
```

### 5.4.2 デバッグのチェックリスト

| チェック項目         | 確認方法                                                          |
| -------------------- | ----------------------------------------------------------------- |
| **行列の形状**       | $X$, $X'$ が $n \times m$ で、対応する列が 1 ステップずれているか |
| **特異値**           | $\sigma_1 \ge \sigma_2 \ge \cdots$ かつ急激にゼロに落ちていないか |
| **固有値**           | 単位円付近に分布しているか（発散・収束しすぎていないか）          |
| **再構成誤差**       | 訓練データに対する再構成誤差が許容範囲か                          |
| **モードのスケール** | 可視化して空間パターンが妥当か                                    |
| **周波数**           | 既知の系なら、推定周波数が期待と一致するか                        |

### 5.4.3 よくある問題と対処

1. **再構成誤差が大きい**
   - ランク $r$ を増やす、またはデータの質（ノイズ、サンプリング）を見直す
2. **固有値が実数ばかりで振動モードが出ない**
   - データが実質的に定常的、またはサンプリングが粗い可能性。$\Delta t$ やデータ長を調整
3. **モードがノイズ状**
   - $r$ を減らす、ノイズ除去を施す
4. **数値的に不安定**
   - 特異値の逆数を取る際、ゼロや極小値を切り捨てる（`rcond` や閾値の使用）

---

## 章末のまとめ

- **Python 実装**：NumPy の SVD と `eig` で標準 DMD を実装できる。Exact DMD のモード復元式を用いる。
- **MATLAB・Julia**：同じアルゴリズムを各言語の線形代数ルーチンで実装可能。既存ライブラリ（PyDMD, harvey 等）の利用も有効。
- **数値的注意点**：ランク $r$ の選択、正規化、ノイズ対策が重要。理論的詳述は第19章参照。
- **デバッグ**：合成データで検証し、行列形状・特異値・固有値・再構成誤差を確認する。

次章（第6章）では、実際のデータを用いた**はじめての DMD 解析**と、可視化・解釈の手順を学びます。
