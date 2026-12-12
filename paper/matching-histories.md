---
title: "Sharp asymptotics and stability for the maximum number of matching coalescent histories"
author: '`Bill Parker\\[2pt]\small Mind37`{=latex}'
date: "December 12, 2026"
documentclass: article
classoption: [11pt]
geometry: margin=1in
numbersections: true
colorlinks: true
linkcolor: navyink
urlcolor: navyink
header-includes: |
  \usepackage{amsmath,amssymb,amsthm,booktabs,tikz,needspace}
  \definecolor{navyink}{HTML}{164864}
  \definecolor{pine}{HTML}{087568}
  \newtheorem{theorem}{Theorem}
  \newtheorem{lemma}[theorem]{Lemma}
  \newtheorem{corollary}[theorem]{Corollary}
  \newcommand{\HH}{\mathcal H}
  \newcommand{\Tr}{\operatorname{Tr}}
  \allowdisplaybreaks[1]
  \setlength{\emergencystretch}{1em}
  \widowpenalty=10000
  \clubpenalty=10000
abstract: |
  A matching coalescent history assigns mergers to branches of a species tree with the same topology as the gene tree. Let $M(n)$ be the largest number of such histories over rooted binary trees with $n$ leaves. We prove that
  $$
  \log M(n)=n\log n-n\log\log n-(1+c)n
  +\frac{n\log\log n}{\log n}+O\left(\frac{n}{\log n}\right),
  $$
  where $c=\sum_{j\ge1}2^{-j}\log(2^j-1)$. A chain above a growing, nearly balanced subtree gives the lower bound and produces faster growth than the lodgepole family. For the upper bound we cut the branches off a longest path into small trees and use their attachment depths to control the counting error. Every tree within $o(n)$ of the maximum on the logarithmic scale has height asymptotic to $n/\log n$, and all but a vanishing fraction of its internal vertices have depth at least $(1-\varepsilon)$ times its height for each fixed $0<\varepsilon<1$. We also compute the maxima through 40 leaves.
---

# Introduction

How many ways can the mergers in a gene tree be placed on a species tree when their branching patterns agree? A merger can occur on the branch immediately above its corresponding divergence or on an earlier ancestral branch. Several mergers may occur on the same branch. Even with one sampled lineage per species and the two labeled trees fixed, the number of choices depends strongly on the tree shape.

Rosenberg [7] obtained a recursion for counting these assignments, called *matching coalescent histories*, and gave general bounds and small examples. The maximum over shapes is recorded as OEIS A306422 [8]. It gives the worst-case number of terms for algorithms that sum separately over ordinary matching histories.

A caterpillar has all its internal vertices on a path and has $C_{n-1}$ histories, where $C_j$ is the $j$th Catalan number. Disanto and Rosenberg [4] showed that growing a caterpillar above any *fixed* seed changes the leading multiplier but preserves Catalan-scale growth. In contrast, their lodgepole family, obtained by repeatedly attaching a pair of sibling leaves, has double-factorial growth on odd sizes [3]. Its log count is $\tfrac12 n\log n+O(n)$. They asked whether other families grow faster.

We let the seed grow with the tree. Each link in the chain adds a possible branch for every merger in the seed, but costs a vertex that could have enlarged the seed. We show that the optimal height is asymptotic to $n/\log n$.

## Model and results

Let $T$ be a rooted binary tree with $n\ge2$ distinctly labeled leaves. Each internal vertex has two children. Use the same tree for the gene and species topologies, and include the stem above the species-tree root. Write $I(T)$ for the internal vertices, $N=n-1$ for their number, and $d_v$ for the depth of $v$ in edges from the root. The height $h=1+\max_{v\in I(T)}d_v$ is the number of internal vertices on a longest root-to-leaf path.

By the definition in [3, §2.1], the branch assigned to a merger at $v$ must subtend all its descendant leaves. The eligible branches are exactly the incoming branches of $v$ and its ancestors, with the stem counted first. Assign each branch its position along this path. A history is then a labeling $a$ satisfying
\begin{equation}\label{eq:labels}
1\le a_v\le d_v+1,\qquad a_v\le a_w\quad\text{if $v$ is an ancestor of $w$}.
\end{equation}
Indeed, the eligible path for $v$ is a prefix of that for $w$, so the second condition says that the ancestral merger is on the same or an earlier branch. The branch at a specified position is unique for each vertex. This is the rank formulation of Fargo, Hazel and Platt [5, Theorem A.3], shifted by one. Simultaneous relabeling of the leaves preserves all counts.

Let $\HH(T)$ count the labelings in \eqref{eq:labels} and let $M(n)=\max_T\HH(T)$. All logarithms are natural. Define
$$
 c=\sum_{j\ge1}2^{-j}\log(2^j-1)=0.945755302159\ldots,\qquad
 L=\log N,\qquad u=\log L .
$$
We use $L$ and $u$ only for sufficiently large $N$.

\begin{theorem}[Maximum]\label{thm:growth}
As $n\to\infty$,
\begin{equation}\label{eq:main}
 \log M(n)=N(L-u-1-c)+\frac{Nu}{L}+O(N/L).
\end{equation}
In particular,
$$
 \lim_{n\to\infty} M(n)^{1/n}\frac{\log n}{n}
 =e^{-1-c}=0.142879265555\ldots .
$$
\end{theorem}

To describe the trees that approach this bound, set
$$
 \Delta=\log M(n)-\log\HH(T),\quad
 x=\frac{hL}{N},\quad D=\sum_{v\in I(T)}\left(1-\frac{d_v+1}{h}\right).
$$
The quantity $D$ measures the total shortfall from the largest possible number of eligible branches, in units of $h$.

\begin{theorem}[Stability]\label{thm:stability}
Uniformly for trees with $\Delta\le N$,
\begin{equation}\label{eq:stability}
 N(x-1-\log x)+D\le 2\Delta+O(N/L).
\end{equation}
In particular, if $\Delta=o(N)$ then $h\sim n/\log n$. For each fixed $0<\varepsilon<1$,
\begin{equation}\label{eq:concentration}
 \frac{\#\{v\in I(T):d_v<(1-\varepsilon)h\}}{N}
 \le \frac{1}{\varepsilon}\left(\frac{2\Delta}{N}+O(1/L)\right).
\end{equation}
\end{theorem}

For an exact maximizer, the relative error in $h\sim N/L$ is $O(L^{-1/2})$, and only $O_\varepsilon(N/L)$ internal vertices can have depth below $(1-\varepsilon)h$. This last order is sharp since the longest path itself contributes $\Theta_\varepsilon(h)$ such vertices. The conclusion concerns the locations of the vertices in the tree. A history may assign their mergers to much earlier branches.

# Counting on a subtree

We first remove the individual depth caps and allow every vertex the same set of labels. We will use this count twice, on the large subtree in the construction and on many small pieces in the upper bound.

Let $B$ be a rooted tree on $b$ vertices with at most two children per vertex. Fill missing child positions with external leaves so that there are $\ell=b+1$ external leaves. The empty tree corresponds to a single external leaf. Put
$$
 P(B)=\prod_{v\in B} b_v,
$$
where $b_v$ counts vertices of $B$ in the subtree rooted at $v$, including $v$. Set $P(\varnothing)=1$. Each $b_v$ is one less than the corresponding external leaf count. Thus $P$ is the product $\pi_{-1}$ of Cleary, Fischer and St. John [2, Corollary 4.7 in the preprint], who identify its exact minimizer. We give a short bound uniform in $b$.

\begin{lemma}\label{lem:hook}
For every $B$,
$$
 \log P(B)\ge \ell c-\log\ell-2\log2 .
$$
For each $\ell$ there exists a tree with $\ell$ external leaves for which
$\log P(B)\le\ell c+O(\log^2\ell)$.
\end{lemma}

\begin{proof}
Define $f(y)=\sum_{j\ge1}2^{-j}\log(2^j y-1)$ for $y\ge1$. The summands are nonnegative and bounded by $2^{-j}(j\log2+\log y)$. Thus $f$ is finite and concave, $f(1)=c$, and $f(y)\le\log y+2\log2$. Shifting the index gives
$$
 2f(y/2)=\log(y-1)+f(y)\qquad(y\ge2).
$$
We prove $\log P(B)\ge\ell c-f(\ell)$ by induction. For $\ell=1$ both sides vanish. At a split into $r$ and $\ell-r$ external leaves the root contributes $\log(\ell-1)$. The inductive bounds give
$$
 \log P(B)\ge\ell c+\log(\ell-1)-f(r)-f(\ell-r)
 \ge\ell c-f(\ell)
$$
by concavity and the identity above. Equality holds for a perfect tree, in which every split is equal.

For general $\ell$, take one perfect tree for each power of two in its binary expansion and join their roots by a binary tree. These parts contribute at most $\ell c$ in total. At most $\lfloor\log_2\ell\rfloor$ joining vertices each contribute at most $\log\ell$.
\end{proof}

In a perfect tree on $2^k$ external leaves there are $2^{k-j}$ vertices of subtree size $2^j-1$ for $1\le j\le k$. Dividing $\log P$ by $2^k$ therefore gives the first $k$ terms of $c$. In base two this is the heap information constant $c/\log2=1.364436\ldots$ of Gonnet and Munro [6, Theorem 4].

Let $W(B,m)$ count weakly increasing labelings down the paths of $B$ with values in $\{1,\ldots,m\}$. This is the order polynomial of the ancestry poset. The lower bound below also follows from the general order-polynomial inequality of Chan, Pak and Panova [1] and the tree hook-length formula. We include a direct proof of both bounds to keep track of equal labels.

\begin{lemma}\label{lem:weak}
If $B$ is nonempty and its height in vertices is $a$, then for $m\ge1$,
$$
 \frac{m^b}{P(B)}\le W(B,m)\le\frac{(m+a-1)^b}{P(B)} .
$$
\end{lemma}

\begin{proof}
A singleton gives equality. For $a\ge2$, a root label $m-i+1$ leaves $i$ possible values, including that label, in each child tree $C$. Thus
$$
 W(B,m)=\sum_{i=1}^m\prod_C W(C,i),\qquad P(B)=b\prod_C P(C).
$$
The nonempty child trees have total size $b-1$ and height at most $a-1$. By induction, multiplying $W(B,m)$ by $\prod_C P(C)$ puts it between
$\sum_{i=1}^m i^{b-1}$ and $\sum_{i=1}^m(i+a-2)^{b-1}$.
The first sum is at least $\int_0^m t^{b-1}\,dt=m^b/b$. The second is at most $\int_{a-1}^{m+a-1}t^{b-1}\,dt\le(m+a-1)^b/b$.
\end{proof}


# A chain above a growing subtree

Choose $s=\lfloor N/L\rfloor$ and take a tree $B$ with $N-s$ internal vertices as in the second part of Lemma \ref{lem:hook}. Above it place $s$ new vertices in a chain, each with one additional leaf. The resulting species tree has exactly $n$ leaves. Figure \ref{fig:chain} shows the construction.

\begin{figure}[ht]
\centering
\begin{tikzpicture}[x=0.88cm,y=0.72cm,thick]
  \draw[navyink,line width=1.4pt] (-.85,0)--(4,0);
  \foreach \i in {0,1,2,3}{
    \draw[black!60] (\i,0)--(\i+.5,.86);
    \fill[black!60] (\i+.5,.86) circle (2pt);
    \fill[navyink] (\i,0) circle (2.6pt);
  }
  \foreach \i in {1,2,3,4,5}{
    \node[below,navyink,font=\small] at (\i-1.5,-.04) {$\i$};
  }
  \foreach \sign in {-1,1}{
    \draw[pine] (4,0)--(5,1.36*\sign);
    \fill[pine] (5,1.36*\sign) circle (2.6pt);
    \foreach \j in {-1,1}{
      \draw[pine] (5,1.36*\sign)--(6,1.36*\sign+.66*\j);
      \fill[pine] (6,1.36*\sign+.66*\j) circle (2.6pt);
      \foreach \k in {-1,1}{
        \draw[black!60] (6,1.36*\sign+.66*\j)--(7,1.36*\sign+.66*\j+.3*\k);
        \fill[black!60] (7,1.36*\sign+.66*\j+.3*\k) circle (2pt);
      }
    }
  }
  \fill[pine] (4,0) circle (2.6pt);
  \node[font=\small,navyink] at (1.4,-1.2) {common branches};
  \node[font=\small,pine,anchor=west] at (7.35,0) {core $B$};
\end{tikzpicture}
\caption{A chain of four vertices above a perfect eight-leaf core. The root is on the left. Each core event can use all five numbered branches if the chain events use branch 1. The grey endpoints are leaves.}
\label{fig:chain}
\end{figure}

Assign every chain event to the stem. Each merger in $B$ can use any of the first $s+1$ branches, including the incoming branch of the core root, subject to weak ancestry order. Distinct labelings give distinct histories. Both lemmas now give
\begin{align}
 \log M(n)&\ge \log W(B,s+1)\notag\\
 &\ge (N-s)\log(s+1)-c(N-s+1)-O(L^2)\notag\\
 &\ge N(L-u-1-c)+\frac{N(u+c)}{L}-O(L^2).
 \label{eq:lower}
\end{align}
Here $s=N/L+O(1)$ and $\log(s+1)=L-u+O(L/N)$. This already exceeds the lodgepole growth rate. The core in this construction contains a fraction tending to one of all internal vertices, so fixed-seed asymptotics do not apply.

# Bounding all tree shapes

## Localizing the height

For any fixed tree choose a longest path. Ignoring the individual caps along it gives at most $\binom{2h-1}{h}\le4^h$ weak sequences of length $h$ with entries in $1,\ldots,h$. Every vertex off that path has at most $h$ choices. Hence
\begin{equation}\label{eq:crude}
 \log\HH(T)\le h\log4+(N-h)\log h .
\end{equation}
We first show that for $\Delta\le N$ there exist absolute constants $0<A<1<B_0$ such that
\begin{equation}\label{eq:range}
 A\le x=hL/N\le B_0
\end{equation}
for all sufficiently large $N$. Indeed, \eqref{eq:lower} gives $\log\HH(T)/N\ge L-u-C$ for some absolute $C$. If $x\le1$, dividing \eqref{eq:crude} by $N$ and dropping the nonpositive term $-(h/N)\log h$ gives $-C\le\log x+(\log4)/L$. If $x\ge1$, the right side of \eqref{eq:crude} divided by $N$ is
$$
 L-u+\log x-x\left(1-\frac{u-\log x+\log4}{L}\right).
$$
The factor in parentheses is at least $1/2$ for large $N$. Thus $\log x-x/2\ge-C$, proving the other bound.

## A penalty for shallow vertices

The next estimate retains information lost in \eqref{eq:crude}. Cutting the tree creates an error of order $\log(b+1)$ for each piece of size $b$. Small pieces may occur at nearly every level of the path. To control their total error we use the fact that a piece attached high in the tree has fewer available branch labels.

\begin{lemma}\label{lem:blocks}
Uniformly over trees satisfying \eqref{eq:range},
\begin{equation}\label{eq:blockbound}
 \log\HH(T)\le (N-h)(\log h-c)-\tfrac12D+O(N/L).
\end{equation}
\end{lemma}

\begin{proof}
Remove the internal vertices of the chosen path. The remaining forest has at most one component attached to each path vertex, since at most one child can lead off the path. Work with internal vertices only. Set $K=\lfloor\sqrt N\rfloor$.

Process each component from its leaves upward. At each vertex collect that vertex and the portions of its child trees that have not yet been cut off. If the collection has at least $K$ vertices, cut it off as a block and pass nothing upward. Otherwise pass the collection to the parent. At the component root keep any nonempty remainder as one last block. Each cut block has size between $K$ and $2K-1$, since each child contributes fewer than $K$ vertices. Each component gives at most one residual block of size below $K$, and that block contains the component root.

Let $b_i,a_i,q_i$ be the size, height in vertices and original root depth of block $B_i$. Then $\sum_i b_i=N-h$, $a_i\le b_i<2K$, and the number $r$ of blocks is at most $N/K+h$. The largest cap in block $i$ is $m_i=q_i+a_i\le h$. Dropping constraints between blocks and replacing each individual cap by the largest cap in its block gives
$$
 \HH(T)\le4^h\prod_i W(B_i,m_i).
$$
Every history is determined by its restrictions to these blocks and the path. We need no factor for the choice of path or partition, since both are fixed.

Write $D_i=\sum_{v\in B_i}(1-(d_v+1)/h)$. By Lemmas \ref{lem:hook} and \ref{lem:weak}, with all subtree sizes recomputed within the block,
$$
 \log W(B_i,m_i)
 \le b_i\log(m_i+a_i-1)-cb_i+\log(b_i+1)+2\log2.
$$
For each $v\in B_i$, $m_i+a_i-1=q_i+2a_i-1\le d_v+1+4K$. Applying $\log z\le z-1$ to $(m_i+a_i-1)/h$ and summing over these vertices gives
$$
 b_i\log(m_i+a_i-1)\le b_i\log h-D_i+4Kb_i/h.
$$
The path contributes exactly $(h-1)/2$ to $D$. As $r+h+NK/h=O(N/L)$ by \eqref{eq:range}, we have
\begin{equation}\label{eq:before}
 \log\HH(T)\le(N-h)(\log h-c)-D+\sum_i\log(b_i+1)+O(N/L).
\end{equation}

There are at most $N/K$ cut blocks, contributing $O((N/K)\log N)=O(N/L)$ to the sum. For a residual block put $t_i=(h-q_i)/h$. Its vertices have $d_v+1\le q_i+b_i$, so
$$
 b_i t_i\le D_i+b_i^2/h\le D_i+Kb_i/h .
$$
Since $0<t_i\le1$, we have $(1+b_i)t_i\le 2(1+b_i t_i/2)$. Consequently
\begin{equation}\label{eq:residual}
 \log(1+b_i)\le\log(2/t_i)+\tfrac12D_i+Kb_i/(2h).
\end{equation}
The residual roots are roots of distinct original components, hence have distinct depths $q_i$ in $\{1,\ldots,h-1\}$. This is where binary branching enters the summation. We obtain
$$
 \sum_{\rm residual}\log(2/t_i)
 \le h\log2+\sum_{j=1}^h\log(h/j)
 \le h\log2+\int_0^h\log(h/y)\,dy
 =h(1+\log2).
$$
Thus the sum in \eqref{eq:before} is at most $D/2+O(N/L)$. This proves \eqref{eq:blockbound}.
\end{proof}

## Optimization and stability

\begin{proof}[Proof of Theorems \ref{thm:growth} and \ref{thm:stability}]
Put $\phi(x)=x-1-\log x$ and $G=N(L-u-1-c)+Nu/L$. For $\Delta\le N$, the height range \eqref{eq:range} holds. Expanding the main term of Lemma \ref{lem:blocks} gives
$$
 (N-h)(\log h-c)
 =G-N\phi(x)+\frac{N}{L}\big((x-1)u+x(c-\log x)\big).
$$
On $[A,B_0]$, the function $x(c-\log x)$ is bounded and
$\phi(x)\ge (x-1)^2/(2B_0^2)$ by Taylor's theorem. Hence
$$
 \frac{u}{L}|x-1|
 \le \frac{(x-1)^2}{4B_0^2}+\frac{B_0^2u^2}{L^2}
 \le \tfrac12\phi(x)+O(1/L),
$$
since $u^2=o(L)$. Substitution yields the uniform inequality
\begin{equation}\label{eq:master}
 \log\HH(T)\le G-\tfrac12\big(N\phi(x)+D\big)+O(N/L).
\end{equation}
Taking a maximizer and using nonnegativity of both penalties gives the upper bound in \eqref{eq:main}. Equation \eqref{eq:lower} supplies the lower bound. Replacing $N=n-1$ by $n$ in the main expression changes it by $O(\log n)$, giving the expansion in the abstract and the stated limit.

For any tree in the indicated range, \eqref{eq:main} and \eqref{eq:master} give \eqref{eq:stability}. The quadratic bound on $\phi$ shows that $|x-1|=O(\sqrt{\Delta/N+1/L})$. Finally,
$$
 \sum_{v\in I(T)}(1-d_v/h)=D+N/h.
$$
Each vertex counted in \eqref{eq:concentration} contributes more than $\varepsilon$. Divide by $\varepsilon N$ and use $1/h=O(L/N)$ to obtain the result.
\end{proof}


# Transfer systems and finite maxima

## A consequence for tree posets

Order the internal vertices of $T$ by ancestry with the root least. Fargo, Hazel and Platt [5, Theorem A.3] give a bijection between matching histories and transfer systems on this poset. In their rank description, subtracting one from each label in \eqref{eq:labels} gives an order-preserving map bounded above by the rank. The inverse chooses the unique ancestor of the prescribed rank, allowing the vertex itself.

\begin{corollary}
Among root-minimal tree posets $Q$ on $N$ vertices with at most two children per vertex in the Hasse diagram,
$$
 \max_Q |\Tr(Q)|=M(N+1),
$$
where $\Tr(Q)$ is the set of transfer systems of \textup{[5]}. Theorems \ref{thm:growth} and \ref{thm:stability} apply to these counts, with height measured in vertices.
\end{corollary}

\begin{proof}
Fill the vacant child positions of $Q$ by external leaves. There are $2N-(N-1)=N+1$ such positions. Conversely, deleting the leaves of a binary species tree recovers an internal tree of this kind. Depths of retained vertices are unchanged. Apply the bijection above.
\end{proof}

## Exact computation

Write $H(T,m)$ for the number of histories with the stem divided into $m$ segments. Thus $H(T,1)=\HH(T)$ and a leaf gives one for every $m$. With child trees $T_1,T_2$, Rosenberg's recursion [7, Theorem 3.1] is
\begin{equation}\label{eq:rec}
 H(T,m)=\sum_{i=1}^m H(T_1,i+1)H(T_2,i+1).
\end{equation}
Here the root event uses the $i$th segment counted from the bottom. Each child has its incoming branch and the first $i$ segments available. The extra branch accounts for the difference from the common-cap recursion in Lemma \ref{lem:weak}.

For example, with four leaves the balanced tree has two independent child mergers, each with two choices, giving four histories. In the caterpillar the two nonroot mergers lie on a path. Their allowed label pairs are
$(1,1),(1,2),(1,3),(2,2),(2,3)$, giving five histories. Already at this size the tree minimizing the hook product differs from the one maximizing histories.

For a target of $n$ leaves, store the vector of values $H(T,m)$ for $1\le m\le n-k+1$ for each retained $k$-leaf shape. A subtree with $k$ leaves has at most $n-k$ ancestors, since each requires at least one leaf outside the subtree and the sibling subtrees are disjoint. Each step down the tree increases the required stem length by at most one. The truncation therefore preserves every coordinate needed at the root.

Start with the all-ones vector for a leaf. For each $k$ in increasing order, form all pairs of retained vectors on $j$ and $k-j$ leaves with $1\le j\le\lfloor k/2\rfloor$, using \eqref{eq:rec} to compute the parent vector. Merge equal vectors and discard any vector bounded coordinatewise by another. Products of nonnegative entries and prefix sums preserve this order. By induction every discarded shape has a retained replacement that weakly improves all required coordinates, and every retained vector comes from an actual tree. At $k=n$ the largest first coordinate is therefore $M(n)$. This procedure may discard tied shapes.

\begin{table}[t]
\centering
\small
\begin{tabular}{@{}rr@{\qquad}rr@{}}
\toprule
$n$ & $M(n)$ & $n$ & $M(n)$\\
\midrule
1 & 1 & 21 & 102762221376 \\
2 & 1 & 22 & 535911668296 \\
3 & 2 & 23 & 3028112305026 \\
4 & 5 & 24 & 16552197023868 \\
5 & 14 & 25 & 94984618733736 \\
6 & 42 & 26 & 560999412487412 \\
7 & 138 & 27 & 3319797976661304 \\
8 & 462 & 28 & 20993790851298936 \\
9 & 1663 & 29 & 125324820642629694 \\
10 & 6160 & 30 & 822476651677225092 \\
11 & 23478 & 31 & 5109111388255363496 \\
12 & 95490 & 32 & 34767700998890012904 \\
13 & 379266 & 33 & 235000157125253543784 \\
14 & 1688384 & 34 & 1609752115995623937098 \\
15 & 7369882 & 35 & 11353472884915649857508 \\
16 & 34295362 & 36 & 78441324154127920443436 \\
17 & 159940455 & 37 & 571798940465836116104802 \\
18 & 764703420 & 38 & 4144505151373050889911204 \\
19 & 3799298034 & 39 & 32148178483273116344165178 \\
20 & 18571246878 & 40 & 237591140635098367774674720 \\
\bottomrule
\end{tabular}
\caption{Maximum numbers of ordinary matching coalescent histories. The one-leaf tree has one empty history. Entries through nine leaves agree with A306422 \textup{[8]}.}
\label{tab:counts}
\end{table}

\Needspace{7\baselineskip}
Table \ref{tab:counts} reports the resulting maxima. We checked them through 16 leaves by evaluating \eqref{eq:rec} on every unordered shape without pruning. Through ten leaves we also enumerated eligible branch assignments directly. At six leaves both the caterpillar and the tree with two successive side leaves above a balanced four-leaf subtree attain 42. At every other size from two through sixteen the exhaustive search found one maximizing shape. Above sixteen we recounted one retained witness at each size. The asymptotic results do not depend on these computations.

# Further questions

The height and concentration estimates leave open the order of the side subtrees along a longest path. For example, does every size admit a maximizer with a leaf child at the root? In that case the other subtree must maximize $H(T,2)$ at its size, which explains why knowing only the sequence of ordinary maxima is insufficient for a recursive construction.

A second question concerns the term of order $N/\log N$. The lower bound \eqref{eq:lower} gives a contribution of at least $cN/L-O(L^2)$ beyond $G$. The number of choices for path events and the cost of separating residual blocks can both affect the upper estimate at this scale. Does $(L/N)(\log M(n)-G)$ have a limit?

\clearpage

# Computational materials {.unnumbered}

The accompanying Python programs use integer counts. `matching_histories.py` implements the profile search and `audit_matching_histories.py` runs the comparisons through 40 leaves. `check_proof01.py` and `check_blocks.py` test the auxiliary bounds and depth calculations on small trees. The latter checks include 58,973 combinations of shape, longest path and block threshold through 15 leaves. They test the partition and the depth estimates used in Lemma \ref{lem:blocks}. Floating-point evaluations of the potential $f$ in the test suite serve only as numerical checks. The programs, their outputs and the source of this paper are archived at Zenodo, <https://doi.org/10.5281/zenodo.25130018> (the DOI resolves to the latest version), and maintained on GitHub, <https://github.com/Mind37/matching-coalescent-histories>, under the MIT license.

# Acknowledgments {.unnumbered}

OpenAI's ChatGPT and Codex assisted with the mathematical arguments, computer programs, literature search and drafting of the manuscript.

# References {.unnumbered}

\small

[1] S. H. Chan, I. Pak and G. Panova, [Effective poset inequalities](https://doi.org/10.1137/22M1532317), *SIAM Journal on Discrete Mathematics* **37** (2023), 1842--1880.

[2] S. Cleary, M. Fischer and K. St. John, [The GFB tree and tree imbalance indices](https://doi.org/10.1007/s11538-025-01522-1), *Bulletin of Mathematical Biology* **87** (2025), article 145. [arXiv:2502.12854](https://arxiv.org/abs/2502.12854).

[3] F. Disanto and N. A. Rosenberg, [Coalescent histories for lodgepole species trees](https://doi.org/10.1089/cmb.2015.0015), *Journal of Computational Biology* **22** (2015), 918--929.

[4] F. Disanto and N. A. Rosenberg, [Asymptotic properties of the number of matching coalescent histories for caterpillar-like families of species trees](https://doi.org/10.1109/TCBB.2015.2485217), *IEEE/ACM Transactions on Computational Biology and Bioinformatics* **13** (2016), 913--925.

[5] A. Fargo, C. Hazel and D. Platt, [Transfer systems on trees and opposite posets](https://arxiv.org/abs/2609.32009v1), arXiv:2609.32009v1 (2026).

[6] G. H. Gonnet and J. I. Munro, [Heaps on heaps](https://doi.org/10.1137/0215068), *SIAM Journal on Computing* **15** (1986), 964--971.

[7] N. A. Rosenberg, [Counting coalescent histories](https://doi.org/10.1089/cmb.2006.0109), *Journal of Computational Biology* **14** (2007), 360--377.

[8] N. A. Rosenberg, [A306422](https://oeis.org/A306422), Maximal number of coalescent histories among matching pairs of binary, rooted leaf-labeled gene trees and species trees with $n$ leaves, *The On-Line Encyclopedia of Integer Sequences*, OEIS Foundation Inc. (2019). Accessed December 12, 2026.

