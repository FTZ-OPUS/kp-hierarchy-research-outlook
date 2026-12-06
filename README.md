# 可积系统（KP 系列）科研基础梳理与研究方向构想

> 本仓库为本人（可积系统研究所硕士一年级在读）围绕经典 KP（Kadomtsev–Petviashvili）系列整理的 **科研知识储备、论文雏形与未来研究方向构想**（含 LaTeX 源码、编译 PDF 与 SymPy 符号验证脚本）。本文档并非正式发表论文，主要用于沉淀前期理论储备，并梳理后续开题与首篇论文的研究切入点。

---

## 仓库结构

```text
kp-hierarchy-study-notes/
├── README.md                              # 项目说明与核心脉络概览
├── notes/
│   ├── kp_study_notes_and_outlook.tex     # LaTeX 源码（XeLaTeX / ctexart）
│   └── kp_study_notes_and_outlook.pdf     # 编译生成的 PDF 预览版
└── scripts/
    └── verify_kp_lax.py                   # SymPy 符号验证：由 Lax / ZS 方程推导 KP 方程
```

---

## 一、KP 系列核心学习脉络

围绕拟微分算子代数与经典 KP 系列，已梳理的核心等价刻画体系如下：

1. **拟微分算子（$\Psi\mathrm{DO}$）基础**：
   - 形式算子 $P = \sum_{i=-\infty}^{N} a_i \partial^i = P_{\ge 0} + P_{<0}$、广义 Leibniz 规则、算子留数 $\operatorname{Res}_\partial P = a_{-1}$ 与形式共轭 $P^*$。
2. **Lax、Zakharov–Shabat 与 Sato 方程**：
   - Lax 算子 $L = \partial + u_2\partial^{-1} + u_3\partial^{-2} + \cdots$，$B_n = (L^n)_{\ge 0}$；
   - Lax 方程 $\partial_{t_n} L = [B_n, L]$ $\Longleftrightarrow$ Zakharov–Shabat 零曲率方程 $\partial_{t_n} B_m - \partial_{t_m} B_n + [B_m, B_n] = 0$ $\Longleftrightarrow$ Sato 方程 $\partial_{t_n} W = -(L^n)_{<0} W$（其中 $L = W\partial W^{-1}$）。
3. **波函数、双线性恒等式与 $\tau$ 函数**：
   - Baker–Akhiezer 波函数 $\psi(t,\lambda) = W(e^{\xi(t,\lambda)})$ 与共轭波函数 $\psi^*(t,\lambda) = (W^{-1})^*(e^{-\xi(t,\lambda)})$ 满足 $\operatorname{Res}_\lambda(\psi(t,\lambda)\psi^*(t',\lambda)) = 0$；
   - 借助 $\tau(t)$ 与 Miwa 移位 $[\lambda^{-1}]$ 导出 Fay 三割线恒等式及 Hirota 双线性方程：
     $$(D_{t_1}^4 - 4 D_{t_1} D_{t_3} + 3 D_{t_2}^2)\,\tau \cdot \tau = 0.$$
4. **对称性结构**：
   - 平方本征函数势（SEP）$\Omega(q,r) = \int qr\,\mathrm{d}x$ 与谱表示；
   - 平方本征函数对称（Ghost Symmetries）与 Orlov–Schulman 算子 $M$ 生成的附加对称（Additional Symmetries / $W_{1+\infty}$ 代数）。

---

## 二、后续研究方向与论文雏形设想

结合研一阶段的学习进度，初步拟定以下三个可渐进探索的论文切入方向（详见 `notes/kp_study_notes_and_outlook.pdf`）：

- **方向一：KP 系列的对称约束、约化与 Darboux 变换**
  考察 $k$-约束 KP / 对称约束下的规范变换协变性与 $\tau$ 函数行列式（Wronskian / Grammian）解结构。
- **方向二：附加对称与 $W_{1+\infty}$ 代数在推广系列中的结构**
  梳理 BKP / CKP / mKP 等子系列中附加对称的约束保持问题，进一步关注非交换或 $q$-变形框架下的相容性。
- **方向三：符号计算与 AI 辅助推导工具**
  基于 Python（SymPy）构建拟微分算子换位子与 Hirota 双线性方程的自动验算脚本，结合 AI 辅助文献公式核对与推导验证，提升可积系统研究效率。

---

## 三、本地编译与运行

### 1. 编译 LaTeX 笔记（需 `xelatex`）

```bash
cd notes
xelatex kp_study_notes_and_outlook.tex
xelatex kp_study_notes_and_outlook.tex
```

### 2. 运行 KP 方程符号验证脚本

```bash
python3 scripts/verify_kp_lax.py
```

脚本会利用 Leibniz 规则自动计算 $B_2 = \partial^2 + 2u_2$ 与 $B_3 = \partial^3 + 3u_2\partial + 3u_3 + 3u_{2,x}$ 的 Zakharov–Shabat 零曲率条件，消去 $u_3$ 并验证标准 $(2+1)$ 维 KP 方程：

$$\partial_x\bigl(4 u_{t_3} - u_{xxx} - 12 u u_x\bigr) = 3 u_{t_2 t_2}.$$
