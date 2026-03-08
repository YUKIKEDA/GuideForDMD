# 第6章 はじめてのDMD解析

第5章の実装を用いて、実際にDMD解析を行う手順を学びます。まず2次元の簡単な振動系でチュートリアルを実施し、流体シミュレーションデータへの適用の流れ、結果の可視化と解釈、よくある失敗パターンと対処法を説明します。

---

## 6.1 2次元の簡単な振動系（チュートリアル）

### 6.1.1 問題の設定

2つの変数 $x_1(t), x_2(t)$ が、異なる周波数で振動しつつ減衰する系を考えます：

$$x_1(t) = e^{-0.1 t} \cos(2\pi \cdot 1 \cdot t) + 0.5 \, e^{-0.05 t} \cos(2\pi \cdot 2 \cdot t)$$
$$x_2(t) = e^{-0.1 t} \sin(2\pi \cdot 1 \cdot t) + 0.3 \, e^{-0.05 t} \sin(2\pi \cdot 2 \cdot t)$$

状態ベクトルは $\mathbf{x}(t) = [x_1(t), x_2(t)]^\top$ で、$n=2$ 次元です。2つの振動モード（1 Hz と 2 Hz）が重ね合わされています。

### 6.1.2 データの生成

```python
import numpy as np
import matplotlib.pyplot as plt

# パラメータ
dt = 0.05          # サンプリング間隔 [s]
T = 5.0            # 総時間 [s]
t = np.arange(0, T + dt/2, dt)
m = len(t) - 1     # スナップショットペア数

# 真の解: 2つの減衰振動モード
# モード1: 1 Hz, 減衰率 -0.1
# モード2: 2 Hz, 減衰率 -0.05
x1 = np.exp(-0.1 * t) * np.cos(2 * np.pi * 1 * t) \
   + 0.5 * np.exp(-0.05 * t) * np.cos(2 * np.pi * 2 * t)
x2 = np.exp(-0.1 * t) * np.sin(2 * np.pi * 1 * t) \
   + 0.3 * np.exp(-0.05 * t) * np.sin(2 * np.pi * 2 * t)

# スナップショット行列 X: (2, m+1)
X = np.vstack([x1, x2])
```

### 6.1.3 DMDの実行

第5章の `dmd` 関数を使用します（ここでは PyDMD または自作実装を想定）。

```python
# 第5章 5.1.2 で定義した dmd 関数を利用（または PyDMD の DMD クラスなど）
X_mat = X[:, :-1]   # 最初の m 列
X_prime = X[:, 1:]  # 1ステップ先

eigvals, modes, b, omega = dmd(X_mat, X_prime, r=4, dt=dt)  # dmd は第5章参照
```

### 6.1.4 結果の確認

```python
# 周波数 [Hz] と成長率
freq = np.imag(omega) / (2 * np.pi)
growth = np.real(omega)

print("DMD固有値 (離散):", eigvals)
print("周波数 [Hz]:", freq)
print("成長率 [1/s]:", growth)
print("振幅 |b|:", np.abs(b))
```

**期待される結果**：複素共役対により、おおよそ 1 Hz と 2 Hz のモードが検出され、成長率は負（減衰）になります。

### 6.1.5 再構成の検証

```python
# 再構成
def dmd_reconstruct(eigvals, modes, b, k):
    return np.real((modes * b) @ (eigvals ** k))

X_recon = np.column_stack([
    dmd_reconstruct(eigvals, modes, b, k) for k in range(m + 1)
])

# 相対誤差
err = np.linalg.norm(X - X_recon) / np.linalg.norm(X)
print("再構成相対誤差:", err)

# 時系列の比較プロット
fig, axes = plt.subplots(2, 1, figsize=(8, 4), sharex=True)
axes[0].plot(t, X[0, :], 'b-', label='真')
axes[0].plot(t, X_recon[0, :], 'r--', label='DMD再構成')
axes[0].set_ylabel('$x_1$')
axes[0].legend()
axes[1].plot(t, X[1, :], 'b-', label='真')
axes[1].plot(t, X_recon[1, :], 'r--', label='DMD再構成')
axes[1].set_xlabel('$t$ [s]')
axes[1].set_ylabel('$x_2$')
axes[1].legend()
plt.tight_layout()
plt.show()
```

このチュートリアルで、DMD が既知の振動モードを正しく抽出し、再構成できることを確認できます。

---

## 6.2 流体シミュレーションデータへの適用

### 6.2.1 流体データの形式

流体シミュレーション（CFD）では、各格子点で流速 $u, v, w$ や圧力 $p$ などが出力されます。DMD 用のスナップショットは、**空間格子を1次元に並べたベクトル**として構成します。

例：2次元流れで $u, v$ の2変数、格子数 $N_x \times N_y$ の場合、

$$\mathbf{x}_k = \begin{bmatrix} u_{1,1}^{(k)} \\ \vdots \\ u_{N_x,N_y}^{(k)} \\ v_{1,1}^{(k)} \\ \vdots \\ v_{N_x,N_y}^{(k)} \end{bmatrix} \in \mathbb{R}^{2 N_x N_y}$$

のように、$n = 2 \times N_x \times N_y$ 次元のベクトルとします。

### 6.2.2 データの前処理

| 処理               | 目的                                     |
| ------------------ | ---------------------------------------- |
| **平均除去**       | 定常成分を除き、変動成分に注目           |
| **正規化**         | 変数間のスケール差を吸収（必要に応じて） |
| **欠損値の補完**   | 穴あきデータがある場合は補間             |
| **グリッドの扱い** | 非構造格子の場合は節点を1次元にマップ    |

```python
# 例: 平均除去
X_fluct = X - X.mean(axis=1, keepdims=True)
```

### 6.2.3 適用の流れ

```mermaid
flowchart TD
    A[CFD出力: u, v, p 等] --> B[格子点を1次元ベクトルに再構成]
    B --> C[時系列スナップショット行列 X を作成]
    C --> D[前処理: 平均除去・正規化]
    D --> E[DMD 実行]
    E --> F[モードを元の格子形状に戻して可視化]
```

### 6.2.4 注意点

- **データ量**：$n$ が大きい場合は truncated SVD や randomized 法が必須（第11章）
- **サンプリング**：Nyquist 定理に従い、注目する最高周波数の2倍以上のサンプリングレートが必要
- **時間窓**：現象の特徴が捉えられる長さの窓を選ぶ（例：渦脱落の数周期分）

---

## 6.3 結果の可視化と解釈

### 6.3.1 固有値のプロット（$\lambda$ 平面）

複素平面上に DMD 固有値をプロットし、単位円との位置関係で減衰・成長を把握します。

```python
theta = np.linspace(0, 2*np.pi, 100)
plt.figure(figsize=(6, 6))
plt.plot(np.cos(theta), np.sin(theta), 'k--', lw=1, label='単位円')
plt.scatter(np.real(eigvals), np.imag(eigvals), c=np.abs(b), cmap='viridis', s=80)
plt.axhline(0, color='gray', lw=0.5)
plt.axvline(0, color='gray', lw=0.5)
plt.xlabel(r'$\mathrm{Re}(\lambda)$')
plt.ylabel(r'$\mathrm{Im}(\lambda)$')
plt.axis('equal')
plt.colorbar(label='|b|')
plt.legend()
plt.title('DMD固有値（単位円の内側=減衰）')
plt.show()
```

**解釈**：$|\lambda| < 1$ は減衰、$|\lambda| = 1$ 付近は持続振動、$|\lambda| > 1$ は成長を表します。

### 6.3.2 スペクトル図（周波数 vs 振幅）

横軸に周波数、縦軸に振幅 $|b_j|$ をプロットし、重要なモードを特定します。

```python
freq = np.imag(omega) / (2 * np.pi)
amp = np.abs(b)

# 正の周波数のみ（共役と重複するため）
mask = freq >= 0
plt.figure(figsize=(8, 4))
plt.stem(freq[mask], amp[mask], basefmt=' ')
plt.xlabel('周波数 [Hz]')
plt.ylabel('振幅 |b|')
plt.title('DMDスペクトル')
plt.grid(True, alpha=0.3)
plt.show()
```

### 6.3.3 モードの空間可視化（流体の場合）

2次元流れ場の場合、モードを格子形状に戻してカラープロットします。

```python
# モード j を格子形状 (Ny, Nx) に戻す
def reshape_mode(mode, Nx, Ny, n_vars=2):
    n_half = len(mode) // n_vars
    u_mode = np.real(mode[:n_half]).reshape(Ny, Nx)
    v_mode = np.real(mode[n_half:]).reshape(Ny, Nx)
    return u_mode, v_mode

# 例: 1番目のモードを可視化
j = 0
u_mode, v_mode = reshape_mode(modes[:, j], Nx, Ny)
plt.figure(figsize=(10, 4))
plt.subplot(121)
plt.pcolormesh(X_grid, Y_grid, u_mode, shading='auto')
plt.colorbar(label='$u$')
plt.title(f'モード{j+1}: $u$ 成分')
plt.subplot(122)
plt.pcolormesh(X_grid, Y_grid, v_mode, shading='auto')
plt.colorbar(label='$v$')
plt.title(f'モード{j+1}: $v$ 成分')
plt.tight_layout()
plt.show()
```

### 6.3.4 再構成の時系列比較

特定の空間点での時系列を、元データと DMD 再構成で比較します。

```python
# 格子点 (ix, iy) に対応するインデックス
idx = ix + iy * Nx  # 1変数の場合
plt.plot(t, X[idx, :], 'b-', label='元データ')
plt.plot(t, X_recon[idx, :], 'r--', label='DMD再構成')
plt.xlabel('$t$')
plt.ylabel('値')
plt.legend()
plt.show()
```

### 6.3.5 解釈のポイント

| 可視化         | 解釈の観点                         |
| -------------- | ---------------------------------- |
| $\lambda$ 平面 | 減衰／成長、単位円付近の持続モード |
| スペクトル     | 支配的な周波数、エネルギー分布     |
| 空間モード     | 渦構造、波面、対称性               |
| 再構成         | 再現精度、重要なモード数           |

---

## 6.4 よくある失敗パターンと対処法

### 6.4.1 再構成誤差が大きい

| 原因              | 対処                                      |
| ----------------- | ----------------------------------------- |
| ランク $r$ が不足 | $r$ を増やす、特異値の減少を確認          |
| 非線形が強い      | カーネル DMD、HODMD を検討（第12章）      |
| ノイズが多い      | 前処理（フィルタ）、$r$ を控えめに、HODMD |
| サンプリング不足  | サンプル数を増やす、$\Delta t$ を調整     |
| データのずれ      | $X$ と $X'$ の対応が正しいか確認          |

### 6.4.2 モードが物理的に解釈しづらい

| 原因             | 対処                                         |
| ---------------- | -------------------------------------------- |
| ランクの取りすぎ | ノイズモードを多く含む。$r$ を減らす         |
| 正規化の影響     | 変数ごとのスケールを確認、必要に応じて正規化 |
| 平均除去の有無   | 定常成分の扱いを統一する                     |
| 複素モードの扱い | 実部・絶対値を可視化、共役対をセットで解釈   |

### 6.4.3 固有値が実数ばかり（振動モードが出ない）

| 原因               | 対処                       |
| ------------------ | -------------------------- |
| データがほぼ定常   | 変動成分を強調、平均除去   |
| $\Delta t$ が粗い  | サンプリングレートを上げる |
| データ長が短い     | より長い時系列を取得       |
| 本質的に振動が弱い | 系の性質を再確認           |

### 6.4.4 数値エラー・不安定

| 症状                         | 対処                                   |
| ---------------------------- | -------------------------------------- |
| 特異値がゼロに近い           | ランクを下げる、`rcond` で切り捨て     |
| $\lambda \approx 0$ のモード | 除外するか、正則化を検討               |
| モードが発散                 | $                                      |\lambda| \gg 1$ のモードを除外、長時間予測は慎重に 
| メモリ不足                   | truncated SVD、randomized 法（第11章） |

### 6.4.5 チェックリスト

解析前・解析後の確認に使えるチェックリストです。

- [ ] $X$ と $X'$ の列が 1 ステップずれているか
- [ ] 行列の次元 $(n, m)$ が想定通りか
- [ ] 特異値の減少に異常な段差がないか
- [ ] $\lambda$ 平面で単位円との位置関係が妥当か
- [ ] 再構成誤差が許容範囲か
- [ ] 支配的モードの周波数が既知の物理と整合するか
- [ ] 空間モードのパターンが物理的に妥当か

---

## 章末のまとめ

- **チュートリアル**：2次元の減衰振動系で DMD を実行し、モード抽出と再構成を検証した。
- **流体データ**：格子データを1次元ベクトルに並べ、前処理後に DMD を適用する流れを整理した。
- **可視化**：$\lambda$ 平面、スペクトル図、空間モード、再構成時系列を用いて結果を解釈する。
- **失敗パターン**：再構成誤差、解釈の困難さ、振動モードの欠如、数値不安定に対する対処法を示した。

次章（第7章）からは**理論編**に入り、力学系の基礎と DMD の数学的根拠を学びます。
