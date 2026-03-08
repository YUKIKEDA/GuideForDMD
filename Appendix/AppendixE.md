# 付録E コードリポジトリと実行環境

本ガイドで参照するコードの実行環境とリポジトリについてまとめます。

---

## E.1 推奨環境

### Python

- **Python**：3.8 以上を推奨
- **NumPy**：1.20 以上
- **SciPy**：1.7 以上
- **matplotlib**：可視化用

### インストール例

```bash
pip install numpy scipy matplotlib
```

### 既存ライブラリ（DMD 専用）

```bash
pip install pydmd
# または
pip install pykoopman
```

---

## E.2 コードの構成

本ガイドの第5章・第6章で示した DMD の実装は、次のようなモジュール構成を想定しています。

```
GuideForDMD/
├── README.md
├── Part01/
│   ├── Chapter01.md
│   └── ...
├── Part06/
│   └── Chapter21.md
├── Appendix/
│   └── ...
└── code/           # 実行用コード（別途用意）
    ├── dmd.py      # 第5章の dmd 関数
    ├── tutorial_ch06.py  # 第6章のチュートリアル
    └── requirements.txt
```

---

## E.3 最小実行例

第5章の `dmd` 関数と第6章のチュートリアルをまとめた最小実行例です。`code/` フォルダに配置することを想定しています。

**code/dmd_core.py**

```python
import numpy as np

def dmd(X, Xprime, r=None, dt=1.0):
    """標準DMD（Exact DMD）"""
    n, m = X.shape
    if r is None:
        r = min(n, m) - 1
    r = min(r, min(n, m) - 1)

    U, Sigma, Vh = np.linalg.svd(X, full_matrices=False)
    U_r = U[:, :r]
    Sigma_r = np.diag(Sigma[:r])
    V_r = Vh[:r, :].T.conj()
    Sigma_inv = np.diag(1.0 / Sigma[:r])

    A_tilde = (U_r.conj().T) @ Xprime @ V_r @ Sigma_inv
    eigvals, W = np.linalg.eig(A_tilde)

    modes = np.zeros((n, r), dtype=complex)
    for j in range(r):
        modes[:, j] = (1.0 / eigvals[j]) * (Xprime @ V_r @ Sigma_inv @ W[:, j])

    x0 = X[:, 0]
    b, _, _, _ = np.linalg.lstsq(modes, x0, rcond=None)
    omega = np.log(eigvals) / dt

    return eigvals, modes, b, omega
```

---

## E.4 requirements.txt の例

```
numpy>=1.20
scipy>=1.7
matplotlib>=3.3
```

PyDMD を使う場合：

```
numpy>=1.20
scipy>=1.7
matplotlib>=3.3
pydmd
```

---

## E.5 実行手順

1. Python と必要なパッケージをインストール
2. `code/dmd_core.py` を用意（または PyDMD を利用）
3. 第6章のチュートリアルスクリプトを実行

```python
from dmd_core import dmd
# または
from pydmd import DMD
```

---

## E.6 トラブルシューティング

| 現象                       | 対処                                       |
| -------------------------- | ------------------------------------------ |
| `numpy.linalg.LinAlgError` | 特異値がゼロに近い。ランク $r$ を下げる    |
| メモリ不足                 | truncated SVD、データのサブサンプリング    |
| 固有値が `nan`             | データに異常値がないか確認、正規化の見直し |
