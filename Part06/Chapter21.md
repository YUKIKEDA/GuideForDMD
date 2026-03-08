# 第21章 研究の最前線

DMD は 2010 年の Schmid の論文以降、理論・アルゴリズム・応用の各方面で活発に研究されています。本章では、**近年の重要論文**、**オープンソースツール**、**未解決問題と今後の展望**、**代表文献**を概観します。詳細な文献リストは付録Fを参照してください。

---

## 21.1 近年の重要論文のサーベイ

### 21.1.1  foundational 論文

| 著者・年             | 内容                              |
| -------------------- | --------------------------------- |
| Schmid (2010)        | 標準DMDの体系化、流体への適用     |
| Tu et al. (2014)     | Exact DMD の厳密な定式化          |
| Rowley et al. (2009) | コープマン作用素とDMDの理論的接続 |

これらは DMD 研究の基礎となる論文です。

### 21.1.2 アルゴリズム拡張

- **Total Least-Squares DMD**：ノイズに対する頑健性の向上
- **Optimized DMD**：固有値・振幅の直接最適化
- **HODMD**：高次元拡張によるノイズ耐性
- **DMDc**：制御入力の明示的な取り込み
- **カーネルDMD・EDMD**：非線形 dynamics への拡張
- **Sparsity-Promoting DMD**：モード選択の自動化

### 21.1.3 理論・解析

- **コープマン作用素**：DMD の無限次元観点での位置づけ
- **誤差解析**：ノイズ下での固有値の bias、収束性
- **ベイズDMD**：不確実性の定量化
- **時変系・Windowed DMD**：非定常 dynamics への適応

### 21.1.4 応用

- **流体力学**：乱流、翼まわり、チャネル流れ、噴流
- **構造・振動**：モード同定、損傷検出
- **制御**：MPC、DMDc によるモデル同定
- **他分野**：神経科学、金融、気象、画像処理

最新の進展は、学術データベース（Google Scholar、IEEE Xplore、arXiv など）で "Dynamic Mode Decomposition" をキーワードに検索することで追跡できます。

---

## 21.2 オープンソースツールとライブラリ

### 21.2.1 Python

| ツール        | URL                                                                          | 特徴                                                |
| ------------- | ---------------------------------------------------------------------------- | --------------------------------------------------- |
| **PyDMD**     | [github.com/mathLab/PyDMD](https://github.com/mathLab/PyDMD)                 | 標準DMD、OptDMD、DMDc、HODMD など複数変法をサポート |
| **harvey**    | [github.com/eurika-kaiser/harvey](https://github.com/eurika-kaiser/harvey)   | 流体向け、HODMD、可視化                             |
| **PyKoopman** | [github.com/dynamicslab/pykoopman](https://github.com/dynamicslab/pykoopman) | コープマン作用素、EDMD、カーネルDMD                 |

### 21.2.2 MATLAB

- **MathWorks File Exchange**：DMD 実装が多数公開されている
- **DMD 専用ツールボックス**：学術グループが提供するものを検索可能

### 21.2.3 Julia

- **DynamicalSystems.jl**：力学系解析ライブラリの一部として DMD 関連機能
- **個別パッケージ**：`DynamicModeDecomposition` など（パッケージレジストリで検索）

### 21.2.4 利用時の注意

- バージョンや API が更新されるため、公式ドキュメントで最新情報を確認する
- 本ガイドのアルゴリズムと実装の対応関係は、ライブラリによって異なる場合がある

---

## 21.3 未解決問題と今後の展望

### 21.3.1 理論面

- **誤差の定量的評価**：ノイズ、有限サンプル、離散化に対する収束率や誤差上界のより精密な理論
- **非線形系での保証**：EDMD やカーネルDMD がコープマン作用素をどの程度近似するかの理論的解析
- **時変・非定常系**：パラメータや dynamics が時間変化する場合の統一的な枠組み

### 21.3.2 アルゴリズム面

- **大規模データ**：$n$ が極めて大きい場合の効率的な実装、メモリ使用量の削減
- **オンライン・ストリーミング**：リアルタイム性と精度の両立
- **ハイパーパラメータ**：ランク $r$、正則化パラメータなどの自動選択
- **深層学習との統合**：データ駆動の特徴学習と DMD の動的解析のより深い統合

### 21.3.3 応用面

- **医学・バイオ**：臨床応用に耐える信頼性・解釈可能性の確保
- **リアルタイム制御**：組込み環境での DMD ベース制御の実用化
- **マルチモーダルデータ**：異種センサーデータの統合解析

### 21.3.4 今後の方向性

- **物理インフォームド**：支配方程式や保存則を陽に組み込んだ DMD
- **不確実性の定量化**：ベイズ DMD の実用化とツールの普及
- **解釈可能性**：モードの物理的意味づけを支援する可視化・説明手法

---

## 21.4 代表文献へのリンク・サーベイの要点（詳細は付録F）

### 21.4.1 入門・サーベイ

- Schmid, P. J. (2010). Dynamic mode decomposition of numerical and experimental data. *Journal of Fluid Mechanics*, 656, 5–28.
- Tu, J. H. et al. (2014). On dynamic mode decomposition: Theory and applications. *Journal of Computational Dynamics*, 1(2), 391–421.
- Kutz, J. N. et al. (2016). *Dynamic Mode Decomposition: Data-Driven Modeling of Complex Systems*. SIAM.

### 21.4.2 コープマン・理論

- Rowley, C. W. et al. (2009). Spectral analysis of nonlinear flows. *Journal of Fluid Mechanics*, 641, 115–127.
- Williams, M. O. et al. (2015). A data-driven approximation of the Koopman operator. *Journal of Nonlinear Science*, 25(6), 1307–1346.

### 21.4.3 拡張・応用

- Proctor, J. L. et al. (2016). Dynamic mode decomposition with control. *SIAM Journal on Applied Dynamical Systems*, 15(1), 142–161. （DMDc）
- Williams, M. O. et al. (2015). Extending data-driven Koopman analysis to actuated systems. （DMDc の初期 work）

付録Fには、分野別・テーマ別のより詳細な文献リストを掲載しています。

---

## 章末のまとめ

- **重要論文**：Schmid (2010)、Tu et al. (2014) をはじめ、アルゴリズム拡張・理論・応用の各方面で多くの研究が発表されている。
- **オープンソース**：PyDMD、PyKoopman、harvey など、Python を中心に利用可能なツールがある。
- **未解決問題**：誤差理論、大規模・オンライン処理、ハイパーパラメータ選択、深層学習との統合、応用の信頼性などが今後の課題である。
- **代表文献**：本節と付録Fを起点に、関心のあるテーマを深く学ぶことができる。

以上で本ガイドの本文は一通り完了です。付録（用語集、記号一覧、演習、文献リスト）を参照し、必要に応じて各章に戻って復習してください。
