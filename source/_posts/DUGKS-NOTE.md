---
title: 【笔记】离散统一气体动理论 (低速等温流动)
date: 2026-12-16 11:27:17
tags: [格子Boltzmann方法, LBM碰撞模型]
categories:
- [格子Boltzmann方法, LBM碰撞模型]
---

<style>
    .note-block {
        margin: 20px;
        padding: 15px;
        border: 3px dashed rgba(94, 94, 255, 1);
        background-color: rgba(242, 242, 255, 0.5);
        border-radius: 15px;
        font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
        font-weight: 500;
        transition: all 0.3s ease;
    }
    details {
        background-color: #c5e8f3;
        padding: 10px;
        border-radius: 6px;
    }
</style>

这是自己学习离散统一气体动理论 (Discrete Unified Gas Kinetic Scheme) 的一点点笔记, 兜兜转转也拖了很久. 这次总算把它整理上来了. 虽然只涉及和最简单的 LBM 一样的场景, 但好歹做个备忘.

由于正文内容会非常的长, 这里先把参考文献放上来 —— 不喜欢听碳基小模型雷霆大思考的可以直接跳转相关文献.

# 参考文献

1. Guo, Z., Xu, K. & Wang, R. Discrete unified gas kinetic scheme for all Knudsen number flows: Low-speed isothermal case. _Phys. Rev. E_ 88, 033305 (2013).
2. Guo, Z. & Xu, K. Progress of discrete unified gas-kinetic scheme for multiscale flows. _Adv. Aerodyn._ 3, 6 (2021).
3. 张创 & 郭照立. 离散统一气体动理学格式及其多尺度导热应用. 物理学报. 74, 174702 (2025).
4. Guo, W. & Hou, G. Novel schemes of No-slip boundary conditions for the discrete unified gas kinetic scheme based on the moment constraints. Entropy 25, 780 (2023).

<!--more-->

# 气体动理论的基本概念

(1) 速度分布函数 $f(\boldsymbol{x}, \boldsymbol{\xi}, t)$ 定义为: 在 $t$ 时刻, 以位置 $\boldsymbol{x}$ 为中心的空间微元 $\mathrm{d}\boldsymbol{x}$ 内, 粒子速度在 $\boldsymbol{\xi}$ 和 $\boldsymbol{\xi} + \mathrm{d}\boldsymbol{\xi}$ 之间的分子数量为 $f(\boldsymbol{x}, \boldsymbol{\xi}, t) \mathrm{d}\boldsymbol{x} \mathrm{d}\boldsymbol{\xi}$. 

类似地, 也可由此衍生出诸如密度分布函数、总能分布函数的概念. 【当然, 下文的全部讨论都是基于 **密度分布函数** 进行的】

(2) Boltzmann 方程表述为

$$
\frac{\partial f}{\partial t} + \boldsymbol{\xi} \cdot \frac{\partial f}{\partial \boldsymbol{x}} + \boldsymbol{a} \cdot \frac{\partial f}{\partial \boldsymbol{\xi}} = \Omega(f)
\tag{1}
$$

其中 $\boldsymbol{a}$ 为加速度,  $\Omega(f)$ 为碰撞项. 

(3) 速度分布函数的Maxwell-Boltzmann平衡态分布为: 

$$
f^{eq} = \frac{n}{ (2 \pi R T)^{D/2} } \exp \left[ - \frac{(\boldsymbol{\xi} - \boldsymbol{u})^2}{2 R T} \right]
$$

其中:
* $n = \int f \mathrm{d}\boldsymbol{\xi}$ 为分子数密度. 
* $\boldsymbol{u} = \frac{1}{n} \int \boldsymbol{\xi} f \mathrm{d}\boldsymbol{\xi}$ 为流场速度. 
* $R$ 为气体常数； $T$ 为流场温度 (等温系统的恒温)； $D$ 为问题的维度数量. 

而密度分布函数的Maxwell-Boltzmann平衡态分布为: 

$$
f^{eq} = \frac{\rho}{ (2 \pi R T)^{D/2} } \exp \left[ - \frac{(\boldsymbol{\xi} - \boldsymbol{u})^2}{2 R T} \right]
$$

其中: $\rho$ 为流场密度. 

(4) BGK 碰撞项表示为

$$
\Omega(f) = -\frac{1}{\tau} \left[ f - f^{eq} \right]
$$

(5) 碰撞不变量 $\mathcal{\psi} = [1, \boldsymbol{\xi}, |\boldsymbol{\xi}|^2]$

# DUGKS的基本方法 (不含外力项)  

若暂时不考虑外力作用的部分（即 $\boldsymbol{a} \cdot \frac{\partial f}{\partial \boldsymbol{\xi}}$）, 则 Boltzmann 方程表述为

$$
\frac{\partial f}{\partial t} + \boldsymbol{\xi} \cdot \frac{\partial f}{\partial \boldsymbol{x}} = \Omega(f)
\tag{2}
$$


这里, 我们关注 $t_n$ 时刻某个网格点 $\boldsymbol{x}_i$ 上特定离散速度方向 $\boldsymbol{\xi}_k$ 的分布函数 $f(\boldsymbol{x}_i, \boldsymbol{\xi}_k, t_n)$, 下面简写为 $f_{i,k}^{n}$. 并定义以网格点 $\boldsymbol{x}_i$ 为中心的控制体的体积为 $V_i$. 下文中的所有 $\Omega$ 都使用 **BGK 碰撞项**. 

此时, 对于从 $t_n$ 时刻到 $t_{n+1} = t_n + \Delta t$ 时刻的过程, 我们就可以对这个控制体内的 Boltzmann 方程进行差分, 得到: 
$$
\underbrace{f_{i,k}^{n+1} - f_{i,k}^{n}}_{(a)} + 
\underbrace{
\frac{\Delta t}{V_i} \sum_{j \in N(i)} \left[
    (\boldsymbol{\xi}_k \cdot \boldsymbol{n}_{(ij)}) f_{(ij),k}^{n+1/2} S_{(ij)}
\right]    
}_{(b)} \\ = 
\underbrace{\frac{\Delta t}{2} \left[ \Omega(f_{i,k}^{n+1}) + \Omega(f_{i,k}^{n}) \right]}_{(c)} 
\tag{3}
$$

<div class="note-block">

【1】对于 (a) 项, 我们很容易能看出来是对 $\frac{\partial f}{\partial t}$ 的差分. 

【2】对于 (b) 项, 其含义是计算控制体的界面通量. 毕竟通量也是造成控制体内部分布函数变化的一个原因. 

记 $N(i)$ 是与控制体 $i$ 相邻的所有其他网格,  $j \in N(i)$ 是其中一个与之相邻的控制体. 则: 

* $\boldsymbol{n}_{(ij)} = (\boldsymbol{x}_j - \boldsymbol{x}_i) / \left \| \boldsymbol{x}_j - \boldsymbol{x}_i \right \|_2$ 是控制体 $i$ 与控制体 $j$ 的交界面的单位法向矢量, 方向由控制体 $i$ 指向控制体 $j$. 
* $\boldsymbol{x}_{ij}$ 是控制体 $i$ 与控制体 $j$ 的交界面与 $\boldsymbol{x}_j - \boldsymbol{x}_i$ 的交点. 也就是说存在着:  $(\boldsymbol{x}_{ij} - \boldsymbol{x}_i) \parallel \boldsymbol{n}_{ij}$ 且 $(\boldsymbol{x}_{ij} - \boldsymbol{x}_i) \cdot \boldsymbol{n}_{ij} > 0$. 
* $f_{(ij),k}^{n+1/2} = f(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})$, 其中 $t_{n+1/2} = t_{n} + \Delta t / 2$. 
* $S_{(ij)}$ 是控制体 $i$ 与控制体 $j$ 的交界面的面积. 

【3】对于 (c) 项, 选择用梯形积分格式描述式(2)等号右侧碰撞项 $\Omega$ 的作用. 

</div>

在式(3)中, 我们明显可见仅有的未知量是 $f_{(ij),k}^{n+1/2} = f(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})$ 和 $f_{i,k}^{n+1} = f(\boldsymbol{x}_{i}, \boldsymbol{\xi}_k, t_{n+1})$, 而后者是我们待求的量. 

## 引入辅助分布函数

定义

$$
\begin{aligned}
    \tilde{f} &= f - \frac{\Delta t}{2} \Omega(f) \\
    \tilde{f}^{+} &= f + \frac{\Delta t}{2} \Omega(f)
\end{aligned}
$$

则式(3)可以这样改写: 

$$
\begin{aligned}
[ f_{i,k}^{n+1} &- \frac{\Delta t}{2} \Omega(f_{i,k}^{n+1}) ] - [f_{i,k}^{n} + \frac{\Delta t}{2} \Omega(f_{i,k}^{n})]\\
&= - \frac{\Delta t}{V_i} \sum_{j \in N(i)} \left[
    (\boldsymbol{\xi}_k \cdot \boldsymbol{n}_{(ij)}) f_{(ij),k}^{n+1/2} S_{(ij)}
\right] 
\end{aligned}
$$

把中括号内的表达式用定义的辅助函数代换掉, 即: 

$$
\tilde{f}_{i,k}^{n+1} - \tilde{f}_{i,k}^{+,n} =- 
\frac{\Delta t}{V_i} \sum_{j \in N(i)} \left[
    (\boldsymbol{\xi}_k \cdot \boldsymbol{n}_{(ij)}) f_{(ij),k}^{n+1/2} S_{(ij)}
\right]
\tag{4}
$$

<div class="note-block">

当使用BGK碰撞项时, 两个辅助函数分别展开为: 

$$
\begin{aligned}
\tilde{f} &= f - \frac{\Delta t}{2} \Omega(f) \\
&= f - \frac{\Delta t}{2} \left\{ -\frac{1}{\tau} \left[ f - f^{eq} \right] \right\} \\
&= \frac{2 \tau + \Delta t}{2 \tau} f - \frac{\Delta t}{2 \tau} f^{eq}
\end{aligned}
$$

和

$$
\begin{aligned}
\tilde{f}^{+} &= f + \frac{\Delta t}{2} \Omega(f) \\
&= f + \frac{\Delta t}{2} \left\{ -\frac{1}{\tau} \left[ f - f^{eq} \right] \right\} \\
&= [1 - \frac{\Delta t}{2 \tau}] f + \frac{\Delta t}{2 \tau} f^{eq} \\
&= \frac{2 \tau - \Delta t}{2 \tau + \Delta t} \tilde{f} + \frac{2 \Delta t}{2 \tau + \Delta t} f^{eq}
\end{aligned}
$$

</div>

这种构造方式有一个特点: **不影响守恒量的计算**. 由于 BGK 碰撞项满足如下性质

$$
\int \Omega \mathrm{d}\boldsymbol{\xi} = 0 ,\quad
\int \Omega \boldsymbol{\xi} \mathrm{d}\boldsymbol{\xi} = 0 ,\quad
\int \Omega |\boldsymbol{\xi}|^2  \mathrm{d}\boldsymbol{\xi} = 0,
$$

在 $\tilde{f}$ (或 $\tilde{f}^{+}$) 的速度矩积分中, 和碰撞项有关的部分总能被单独分离出来 [积分的加减法] , 所以也就有: 

$$
\rho = \int \tilde{f} \mathrm{d}\boldsymbol{\xi} ,\quad
\boldsymbol{u} = \frac{1}{\rho} \int \boldsymbol{\xi} \tilde{f} \mathrm{d}\boldsymbol{\xi}.
$$


## 通量的简化计算

对于 $f_{(ij),k}^{n+1/2} = f(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})$ , 我们考虑 $t \in [t_{n}, t_{n+1/2}]$ 这段总时长为 $h = \Delta t / 2$ 的时间段. 那么我们就可以认为 $f_{(ij),k}^{n+1/2}$ 它是在 $t_n$ 时刻, 从点 $\boldsymbol{x}'_{ij} = \boldsymbol{x}_{ij} - h \boldsymbol{\xi}_k$ 沿着 $\boldsymbol{\xi}_k$ 方向迁移过来的. 将式(1)从 $t_{n}$ 到 $t_{n+1/2}$ 沿特征线 $\boldsymbol{\xi}_k$ 积分, 得: 

$$
\begin{aligned}
f(\boldsymbol{x}_{ij}, &\boldsymbol{\xi}_k, t_{n+1/2}) - f(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n}) \\
&= \frac{h}{2} [\Omega(f(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n})) + \Omega(f(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2}))]
\end{aligned}
$$

再次引入下面的辅助函数协助化简: 

$$
\begin{aligned}
\bar{f}     = f - \frac{h}{2} \Omega &= \frac{2 \tau + h}{2 \tau} f - \frac{h}{2 \tau} f^{eq}, \\
\bar{f}^{+} = f + \frac{h}{2} \Omega &= \frac{2 \tau - h}{2 \tau + h} f + \frac{2h}{2 \tau + h} f^{eq}.
\end{aligned}
$$

则

$$
\bar{f}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2}) = \bar{f}^{+}(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n}).
\tag{5}
$$

由于式(5)中的 $\bar{f}^{+}(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n})$ 是 $t_{n}$ 时刻的值, 所以可以使用该时刻上网格点的信息插值得到. 也就是说, 

$$
\bar{f}^{+}(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n}) = \bar{f}^{+}(\boldsymbol{x}_{c}, \boldsymbol{\xi}_k, t_{n}) + (\boldsymbol{x}'_{ij} - \boldsymbol{x}_{c}) \cdot \nabla \bar{f}^{+}(\boldsymbol{x}_{c}, \boldsymbol{\xi}_k, t_{n})
\tag{6}
$$ 

上式中的 $\boldsymbol{x}_{c}$ 是进行插值的中心点, 可以根据迎风特性选取 $\boldsymbol{x}_{i}$ (或 $\boldsymbol{x}_{j}$), 或者采用中心差分从而选择 $\boldsymbol{x}_{ij}$ .  下面仅讲解使用 $\boldsymbol{x}_{ij}$ 时的做法. 

当 $\boldsymbol{x}_{c}=\boldsymbol{x}_{ij}$ 时, 也就意味着 $\nabla \bar{f}^{+}(\boldsymbol{x}_{c}, \boldsymbol{\xi}_k, t_{n})$ 的计算也要跟着用中心差分. 所以: 

$$
\begin{aligned}
    \bar{f}^{+}(\boldsymbol{x}'_{ij}, \boldsymbol{\xi}_k, t_{n}) &= \bar{f}^{+}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n}) + (\boldsymbol{x}'_{ij} - \boldsymbol{x}_{ij}) \cdot \nabla \bar{f}^{+}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n}), \\
    \nabla \bar{f}^{+}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n}) &=
    \frac{\bar{f}^{+}(\boldsymbol{x}_{j}, \boldsymbol{\xi}_k, t_{n}) - \bar{f}^{+}(\boldsymbol{x}_{i}, \boldsymbol{\xi}_k, t_{n})}{\boldsymbol{x}_{j} - \boldsymbol{x}_{i}} .
\end{aligned}
\tag{7}
$$

将式(7)回代到式(5)中, 即可先把 $\bar{f}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})$ 求解出来. 而式(4)所需的 $f_{(ij),k}^{n+1/2} = f(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})$ 则表示为: 

$$
f_{(ij),k}^{n+1/2} = \frac{2 \tau}{2 \tau + h}
\left[
    \bar{f}(\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2}) + \frac{h}{2 \tau} f^{eq} (\boldsymbol{x}_{ij}, \boldsymbol{\xi}_k, t_{n+1/2})
\right] 
\tag{8}
$$

我们前面已经提到了: 碰撞项的速度矩积分为0 , 所以: 计算 $f^{eq}$ 所需要的宏观量是从 $\bar{f}$ 得到的. 对 $\bar{f}$ 的速度积分即可得到 $t_{n+1/2}$ 时刻在 $\boldsymbol{x}_{ij}$ 位置的宏观量. 

## 分子速度空间的离散化 - 以低马赫数情况为例

> 这一小节的内容看着很熟悉对吗？格子Boltzmann方法 (LBM) 在处理低马赫数场景时也是这么做的！ 具体内容参见[“格子Boltzmann方法的DnQb模型”](https://ives0721.github.io/2026/02/18/LBM_DnQb/)部分. 

<div class="note-block">

前面两个小结已经介绍完了在某个特定分子速度 $\boldsymbol{\xi}_{k}$ 下的离散, 这一节则是讨论构建离散速度集及其对应的权重集. 

它的最终目标是让分布函数的某些速度矩积分能够被近似, 从而便于数值计算. 比如: 

$$
\rho = \int f \mathrm{d}\boldsymbol{\xi} = \sum f(\boldsymbol{\xi}_{\alpha}), \quad
\rho \boldsymbol{u} = \int \boldsymbol{\xi} f \mathrm{d}\boldsymbol{\xi} = \sum \boldsymbol{\xi}_{\alpha} (w_i f(\boldsymbol{\xi}_{\alpha}))
$$

这里的 $w_\alpha$ 就是 $\boldsymbol{\xi}_{\alpha}$ 的权重系数. 上面的式子只写了 $\rho$ 和 $\rho \boldsymbol{u}$ 的原因是: BGK 碰撞项不一定完全守恒, 简单来说就是“用分布函数算的速度矩”不一定就全都会等于“用平衡态算的速度矩”. 

$$
W \equiv \sum_{\alpha} \mathcal{\psi}(\boldsymbol{\xi}_{\alpha}) \cdot (w_i f(\boldsymbol{\xi}_{\alpha}))
\neq 
\sum_{\alpha} \mathcal{\psi}(\boldsymbol{\xi}_{\alpha}) \cdot (w_i f^{eq}(\boldsymbol{\xi}_{\alpha}, W))
$$

上面的 $\mathcal{\psi}$ 既可以指代碰撞不变量, 也可通指由 $\boldsymbol{\xi}$ 构成的所有多项式. 这里我们简单介绍如何使用 Gauss-Hermite 积分做到让最简单的零阶矩和一阶矩保持一致的. 

</div>

<!-- 假设我们有一个 $D$ 维空间下的离散速度集合 $\zeta = \{\boldsymbol{\xi}_0, \boldsymbol{\xi}_1, ..., \boldsymbol{\xi}_{b-1}\}$ , 对应的权重系数的集合为 $\mathbb{W} = \{w_0, w_1, ..., w_{b-1}\}$ .  -->

当马赫数远小于1时, 我们可以对平衡态做如下离散: 

$$
\begin{aligned}
    f^{eq} (\boldsymbol{\xi}) &= \frac{\rho}{ (2 \pi R T)^{D/2} } \exp \left( - \frac{|\boldsymbol{\xi}|^2}{2 R T} \right)\\
    & \quad \times 
    \left[
        1 + \frac{\boldsymbol{\xi} \cdot \boldsymbol{u}}{R T} + 
        \frac{(\boldsymbol{\xi} \cdot \boldsymbol{u})^2}{2 (R T)^2} - 
        \frac{|\boldsymbol{u}|^2}{2 R T}
    \right]
\end{aligned}
\tag{9}
$$

此时我们的目标变成了: 

$$
\int \psi(\xi) f^{eq} \mathrm{d}\boldsymbol{\xi} = 
\sum_{\boldsymbol{\alpha}} \mathcal{\psi}(\boldsymbol{\xi}_{\alpha}) \cdot (w_{\boldsymbol{\alpha}} f^{eq}(\boldsymbol{\xi}_{\boldsymbol{\alpha}})), \quad
\psi(\boldsymbol{\xi}) = 1, \boldsymbol{\xi}.
\tag{10}
$$

根据上面的离散平衡态（式(9)）, 我们可以将权函数定义为 : $\displaystyle\exp\left( - \frac{|\boldsymbol{\xi}|^2}{2 R T} \right) (2 \pi R T)^{-D/2}$ . 假设所选求积公式的积分点及对应权重分别为 $\boldsymbol{\xi}_{\boldsymbol{\alpha}}$ 和 $\boldsymbol{W}_{\boldsymbol{\alpha}}$,  则式(10)的权重 $w_{\boldsymbol{i}}$ 表示为

$$
w_{\boldsymbol{\alpha}} = \boldsymbol{W}_{\boldsymbol{\alpha}} (2 \pi R T)^{D/2} \exp\left( \frac{|\boldsymbol{\xi}_{\boldsymbol{\alpha}}|^2}{2 R T} \right)
$$

这里我们可以用 Gauss-Hermite 积分来解决数值积分问题. 假设 $\xi_{\mathrm{\alpha}}$ 和 $\mathrm{W}_{\mathrm{\alpha}}$ 是一维Gauss-Hermite积分的积分点及对应权重, 那么对于我们要计算的 $D$ 维问题, 需要的积分点和积分权重变成了: 

$$
\boldsymbol{\xi}_{\boldsymbol{\alpha}} = (\xi_{\mathrm{\alpha}_1}, \xi_{\mathrm{\alpha}_2}, ..., \xi_{\mathrm{\alpha}_D}), \quad
\boldsymbol{W}_{\boldsymbol{\alpha}} = \mathrm{W}_{\mathrm{\alpha}_1} \mathrm{W}_{\mathrm{\alpha}_2} ... \mathrm{W}_{\mathrm{\alpha}_D}
$$

这里这个加粗的 $\boldsymbol{\alpha}=\mathrm{\alpha}_1 \mathrm{\alpha}_2 ... \mathrm{\alpha}_D$ . 

在计算中, 权重系数 $w_{\boldsymbol{\alpha}}$ 可以被吸收到离散分布函数中, 即:

$$
f_{\boldsymbol{\alpha}} = w_{\boldsymbol{\alpha}} f(\boldsymbol{\xi}_{\boldsymbol{\alpha}}), \quad
f^{eq}_{\boldsymbol{\alpha}} = w_{\boldsymbol{\alpha}} f^{eq}(\boldsymbol{\xi}_{\boldsymbol{\alpha}})
$$

此时, 离散平衡态 $f^{eq}_{\alpha}$ 就变成了

$$
f^{eq}_{\alpha} = \rho W_{\alpha} \times 
\left[
    1 + \frac{\boldsymbol{\xi}_{\alpha} \cdot \boldsymbol{u}}{R T} + 
    \frac{(\boldsymbol{\xi}_{\alpha} \cdot \boldsymbol{u})^2}{2 (R T)^2} - 
    \frac{|\boldsymbol{u}|^2}{2 R T}
\right]
$$

---

# Algorithm example: 二维顶盖驱动流

这里我们以郭照立老师放在ResearchGate的 [nD2Q9-CavDx.c](https://www.researchgate.net/publication/322354969_dugks_cavity) 代码为例进行介绍: 有了一个具体的顶盖驱动流的算例, 相信会更好理解.

## D2Q9 与平衡态

本算例使用 D2Q9 离散速度模型, 其离散速度表示为
$$
\boldsymbol{\xi}_q =\sqrt{3RT}\,\mathbf{c}_q, \quad
\mathbf{c}_q \in\{(0,0),(\pm1,0),(0,\pm1),(\pm1,\pm1)\}
$$
而对应权重为
$$
\begin{cases}
W_0&=\frac{4}{9},\\
W_{1,\ldots,4}&=\frac{1}{9},\\
W_{5,\ldots,8}&=\frac{1}{36}.
\end{cases}
$$
对于低马赫数流动, LBM 通常直接取 $RT=1/3$，所以 $\sqrt{3RT}=1$. 

下面简记 $c_s = \sqrt{RT}$, 则  $\mathbf{c}_q$ (i.e. $\boldsymbol{\xi}_q$) 方向的平衡态为
$$
f^{eq}_q (\rho, \boldsymbol{u}) = \rho W_{q} \times 
\left[
    1 + \frac{\mathbf{c}_q \cdot \boldsymbol{u}}{c_s^2} + 
    \frac{(\mathbf{c}_q \cdot \boldsymbol{u})^2}{2 c_s^4} - 
    \frac{|\boldsymbol{u}|^2}{2 c_s^2}
\right]
\tag{A1}
$$
宏观量由分布函数给出, 密度 $\rho$ 和速度 $\boldsymbol{u}$ 为
$$
\begin{cases}
    \rho = \sum_q \tilde{f}_q = \sum_q f_q \\
    \rho\boldsymbol{u} = \sum_q \mathbf{c}_q \tilde{f}_q = \sum_q \mathbf{c}_q f_q \\
\end{cases}
\tag{A2}
$$
由于碰撞项守恒, 使用变换后的 $\tilde{f}$ 与使用物理 $f$ 算出的速度矩均能得到相同的 $\rho,\boldsymbol{u}$.

## 辅助分布函数

辅助分布函数的形式其实上面已经介绍过了, 这里再抄下来作为回顾 ($\Omega_q = \Omega(f_q)$):

$$
\begin{aligned}
\tilde{f}_q &= f_q - \frac{\Delta t}{2} \Omega_q = \frac{2\tau+\Delta t}{2\tau}f_q - \frac{\Delta t}{2\tau} f_q^{eq}, \\
\tilde{f}_q^+ &= f_q +\frac{\Delta t}{2} \Omega_q = \frac{2\tau-\Delta t}{2\tau+\Delta t}\tilde{f}_q +\frac{2\Delta t}{2\tau+\Delta t} f_q^{eq}.
\end{aligned}
\tag{A3}
$$

对应地, 单元中心使用的半时间步辅助分布定义为
$$
\begin{aligned}
\bar{f}_q^+ &= f_q + {h \Omega_q}/{2} \\
&=\frac{2\tau -\Delta t/2}{2\tau+\Delta t} \tilde{f}_q +\frac{3\Delta t/2}{2\tau+\Delta t} f_q^{eq} \\
&= \tilde{f}_q - w \left(\tilde{f}_q - f_q^{eq}\right) 
\end{aligned}
\tag{A4}
$$
其中 $h = \Delta t / 2$, $w = \frac{3\Delta t/2}{2\tau+\Delta t}$.

> 需要注意的关键恒等式: $\boxed{\tilde{f}_q^+= \frac{4 \bar{f}_{q}^{+}}{3} - \frac{\tilde{f}_{q}}{3}}$. 郭老师在代码里是直接用它做更新的.

## 第 n 步的 DUGKS

对于一个单元中心 $\mathbf{x}_{i,j} = (x_i, y_j)$ , 我们以如下形式简记它在 $t_{n}$ 时刻、 $q$ 方向的分布函数 $f$ (而 $\tilde{f}, \bar{f}, \tilde{f}^{+}, \bar{f}^{+}$ 也是同理)

$$
f_{q,i,j}^{n} = f_{q} (\mathbf{x}_{i,j}, t_{n})
$$

其中 $t_{n} = n \Delta t$.

郭老师的代码采用的是非均匀的矩形网格, 如下图所示. 这里我们的介绍也采用他的这套网格, 方便讲解和理解.

![](./DUGKS-CavityMesh.png)

### Step 1: 网格中心点的碰撞步

记流场密度和速度分别为 $\rho$ 和 $\boldsymbol{u}$,  $w = 3 h/(2\tau + \Delta t)$, 则
$$
\bar{f}_{q}^{+} (\mathbf{x}_{i,j}, t_n) =\tilde{f}_{q}  (\mathbf{x}_{i,j}, t_n)- w \left(\tilde{f}_{q} (\mathbf{x}_{i,j}, t_n) - f_{q}^{eq} (\mathbf{x}_{i,j}, t_n)\right)
\tag{A5}
$$

$$
f_{q}^{eq} (\mathbf{x}_{i,j}, t_n) = f^{eq}_{q} (\mathbf{x}_{i,j}, t_n), \boldsymbol{u}(\mathbf{x}_{i,j}, t_n))
$$  

对所有点做同样的计算, 就得到了辅助函数 $\bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n)$ 的值.

### Step 2: 施加 $\bar{f}^{+}$ 的边界条件

考虑上图中的点 $\mathbf{x}_{i,j}$:  在 $\mathbf{c}_3 = (-1,0), \mathbf{c}_6 = (-1, 1)$ 方向是无滑移的边界节点; 而在 $\mathbf{c}_2 = (1, 0), \mathbf{c}_5 = (1, 1)$ 方向是运动边界. 下面简记边界节点为 $\mathbf{x}_g$, 从 $\mathbf{x}_{i,j}$ 指向边界的方向为 $\mathbf{c}_\mathrm{q}$, 其反方向为 $\mathbf{c}_\mathrm{\bar{q}}$.

在施加边界条件之前, 需要对 $\mathbf{x}_g$ 的分布函数进行估计. 代码中的实现是对内点的线性外推. 仍旧以上图为例, $\bar{f}_{6}^{+}(\mathbf{x}_{i-1,j}, t_n)$ 可以表示为
$$
\begin{aligned}
    \bar{f}_{6}^{+}(\mathbf{x}_{i-1,j}, t_n) &= (1 + \epsilon) \bar{f}_{6}^{+}(\mathbf{x}_{i,j}, t_n) - \epsilon \bar{f}_{6}^{+}(\mathbf{x}_{i+1,j}, t_n), \\
    \text{with}\quad & \epsilon = |\mathbf{x}_{i,j} - \mathbf{x}_{i-1,j}| / |\mathbf{x}_{i+1,j} - \mathbf{x}_{i,j}|
\end{aligned}
\tag{A6}
$$

同理, $\mathbf{x}_g$ 的其他分布函数使用类似方式补全.

（A）对于无滑移边界, 代码中采用了非平衡态反弹格式 (non-equilibrium bounce-back, NEBB)
$$
\bar{f}_{\bar{q}}^{+}(\mathbf{x}_g, t_n) =\bar{f}_{q}^{+}(\mathbf{x}_g, t_n) +\bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n) - \bar{f}_{\bar{q}}^{+} (\mathbf{x}_{i,j}, t_n)
\tag{A7}
$$

（B）对于顶盖的运动边界, 此时 $\mathbf{x}_g = \mathbf{x}_{i,j+1/2}$ (即取正上方的点).

记其运动速度为 $\vec{U}_\text{wall}$, 则采用修正的 NEBB 格式 —— 也就是在式(A7)后面添加修正项:
$$
\bar{f}_{\bar{q}}^{+}(\mathbf{x}_g, t_n) =\bar{f}_{q}^{+}(\mathbf{x}_g, t_n) +\bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n) - \bar{f}_{\bar{q}}^{+} (\mathbf{x}_{i,j}, t_n) - 4 \rho_\text{wall} W_{q} \frac{\mathbf{c}_\mathrm{q} \cdot \vec{U}_\text{wall}}{RT}
\tag{A8}
$$

其中 $\rho_\text{wall}$ 应为上壁的密度:
$$
\rho_\text{wall} = \sum_{c_{\mathrm{q},y} = 0} \frac{1}{2} \left[ \bar{f}_{q}^{+}(\mathbf{x}_{i,j+1}, t_n) + \bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n) \right] + 
\sum_{c_{\mathrm{q},y} > 0} \left[ \bar{f}_{q}^{+}(\mathbf{x}_{i,j+1}, t_n) + \bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n) \right]
$$

- $\bar{f}_{q}^{+}(\mathbf{x}_{i,j+1/2}, t_n) \approx \frac{1}{2} \left( \bar{f}_{q}^{+}(\mathbf{x}_{i,j+1}, t_n) + \bar{f}_{q}^{+}(\mathbf{x}_{i,j}, t_n) \right)$. 这是在用算术平均估计壁面点 (即 $\mathbf{x}_{i,j+1/2}$) 的分布函数.
- 对于 $c_{\mathrm{q},y} > 0$ 部分的求和, 其结果应该是壁面点的 $\bar{f}_{q}^{+}$ ($q$ 取 2,5,6) 之和的两倍. 这里可以参考 Zou-He 边界中的构造方法.

> [注] _个人不太建议在高雷诺数的情况下用 NEBB 格式, 不过在这么个小教程里也不必计较这个._

补全网格所有点的 $\bar{f}_{q}^{+}$ 之后, 便可以开始计算界面通量了 —— 也就是式(4)的右侧项.

### Step 3: 计算界面上的半时间步分布函数

在这一步里, 我们记界面点为 $\mathbf{x}_{f}$. DUGKS 的界面重构来自特征线解
$$
\begin{aligned}
\bar{f}_q(\mathbf{x}_f, t_n + h) &= \bar{f}_q^{+} (\mathbf{x}_f - \boldsymbol{\xi}_q h, t_n) \\
&= \bar{f}_q^{+} (\mathbf{x}_f, t_n) - \boldsymbol{\xi}_q h \cdot \nabla \bar{f}_q^{+} (\mathbf{x}_f, t_n) + O(h^2)
\end{aligned}
\tag{A9}
$$

其中 $h=\Delta t/2$ 为半时间步, 式(A9)的第二行则是在 $\mathbf{x}_{f}$ 上的Taylor展开. 此时的目标就是: 确定半时间步分布函数 $\bar{f}_q(\mathbf{x}_f, t_n + h)$ . 


首先, 让我们以 $x$ 方向上的界面点 $\mathbf{x}_{f} := \mathbf{x}_{i+1/2,j}$ 为例. 

（A）由于 $\mathbf{x}_{f}$ 被布置于网格点中间, 零阶项 $\bar{f}_q^{+} (\mathbf{x}_f, t_n)$ 可以表示为两个网格点的算术平均:
$$
\bar{f}_q^{+} (\mathbf{x}_f, t_n) \approx \frac{1}{2} [\bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n) + \bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n)]
\tag{A10}
$$

在这一步中, 所有的 $\bar{f}_q^{+} (\mathbf{x}_f, t_n)$ 都使用式(A10)进行代换.

（B）一阶项 $\boldsymbol{\xi}_q h \cdot \nabla \bar{f}_q^{+} (\mathbf{x}_f, t_n)$ 要被分为 x 和 y 两个方向的偏导.

对于 x 方向的分量, 可以用矩形网格点的差分来表示
$$
\partial_{x} \bar{f}_q^{+} (\mathbf{x}_f, t_n) \approx [\bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n) - \bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n)] / (2 \Delta x_{+})
$$

其中 $\Delta x_{+} = x_{i+1} - x_i$. 

<details>
<summary>引入：一维非均匀网格的一阶导</summary>

这里我们先引入一个算子 $D_s$. 

假定 $s$ 轴上的函数 $G$, 已知该轴上三个坐标点 $s_{k-1}, s_k, s_{k+1}$ 及其对应函数值 $G_{k-1}, G_k, G_{k+1}$. 记 $r_{+} = |s_{k+1} - s_{k}|, r_{-} = |s_{k} - s_{k-1}|$. 则点 $s_k$ 的一阶导数近似为:
$$\partial_{s} G(s_k) \approx D_s G_k := A_C G_k+A_R G_{k+1}-A_L G_{k-1}$$
其中: $A_C=\frac{r_{+} - r_{-}}{r_{-} r_{+}}$, $A_L=\frac{r_{+}}{r_{-} (r_{-} + r_{+})}$ 和 $A_R=\frac{r_{-}}{r_{+} (r_{-} + r_{+})}$.
</details>

y 方向上的偏导则需要用到附近的界面点 —— 即: $\mathbf{x}_{i+1/2,j-1}, \mathbf{x}_{i+1/2,j}, \mathbf{x}_{i+1/2,j+1}$. 用上面引入的算子来表述就是
$$
\partial_{y} \bar{f}_q^{+} (\mathbf{x}_f, t_n) \approx D_{y} \bar{f}_q^{+} (\mathbf{x}_f, t_n)
$$

其中 $r_{+} := \Delta y_{+} = y_{j+1} - y_j$ 和 $r_{-} := \Delta y_{-} = y_j - y_{j-1}$.

所以
$$
\begin{aligned}
\boldsymbol{\xi}_q h \cdot \nabla \bar{f}_q^{+} (\mathbf{x}_f, t_n) &= \xi_{q,x} h \partial_{x} \bar{f}_q^{+} (\mathbf{x}_f, t_n) + \xi_{q,y} h \partial_{y} \bar{f}_q^{+} (\mathbf{x}_f, t_n) \\
&= \frac{\xi_{q,x} h}{2 \Delta x_{+}} [\bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n) - \bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n)] \\
&\quad + D_{y} \bar{f}_q^{+} (\mathbf{x}_f, t_n)
\end{aligned}
$$

也就有
$$
\begin{aligned}
    \bar{f}_q (\mathbf{x}_{i+1/2,j}, t_n + h) =&
    \frac{1}{2} [\bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n) + \bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n)] \\
    & - \frac{\xi_{q,x} h}{2 \Delta x_{+}} [\bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n) - \bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n)] \\
    & - D_{y} \left( \frac{1}{2} [\bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n) + \bar{f}_q^{+} (\mathbf{x}_{i+1,j}, t_n)] \right)
\end{aligned}
\tag{A11}
$$

<details>
<summary>
同理,
</summary>

我们也可以计算出 $y$ 方向上的界面点 $\mathbf{x}_{f} := \mathbf{x}_{i,j+1/2}$ 的分布函数.

$$
\begin{aligned}
    \bar{f}_q (\mathbf{x}_{i,j+1/2}, t_n + h) =&
    \frac{1}{2} [\bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n) + \bar{f}_q^{+} (\mathbf{x}_{i,j+1}, t_n)] \\
    & - \frac{\xi_{q,y} h}{2 \Delta y_{+}} [\bar{f}_q^{+} (\mathbf{x}_{i,j+1}, t_n) - \bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n)] \\
    & - D_{x} \left( \frac{1}{2} [\bar{f}_q^{+} (\mathbf{x}_{i,j}, t_n) + \bar{f}_q^{+} (\mathbf{x}_{i,j+1}, t_n)] \right)
\end{aligned}
\tag{A12}
$$

具体推导过程不做赘述.
</details>

注意到前面已经说过: 由 $\bar{f}$ 和 $f$ 算出的守恒量速度矩是一致的. 所以, 在界面点 $\mathbf{x}_f$ 上:
$$
\begin{aligned}
    \rho (\mathbf{x}_f, t_n + h) &= \sum_{q} \bar{f}_q (\mathbf{x}_{f}, t_n + h) \\
    \boldsymbol{j}(\mathbf{x}_f, t_n + h) &= \sum_{q} \boldsymbol{\xi}_q \bar{f}_q (\mathbf{x}_{f}, t_n + h) \\
\end{aligned}
\tag{A13}
$$

其中 $\boldsymbol{j} = \rho \boldsymbol{u}$ 为动量.

### Step 4: 有限体积更新


这里让我们回看式(4) —— 由于我们使用的是矩形网格, 那么我们可以把通量简单地重写为
$$
\begin{aligned}
\frac{\Delta t}{V_i} \sum_{j \in N(i)} \left[
    (\boldsymbol{\xi}_k \cdot \boldsymbol{n}_{(ij)}) f_{(ij),k}^{n+1/2} S_{(ij)}
\right] =&
\frac{\Delta t}{\Delta x_i}\xi_{q,x}
\left[ f(\boldsymbol{x}_{i-1/2,j}, \boldsymbol{\xi}_k, t_{n+1/2}) - f(\boldsymbol{x}_{i+1/2,j}, \boldsymbol{\xi}_k, t_{n+1/2}) \right] \\
& +
\frac{\Delta t}{\Delta y_j}\xi_{q,y}
\left[ f(\boldsymbol{x}_{i,j-1/2}, \boldsymbol{\xi}_k, t_{n+1/2}) - f(\boldsymbol{x}_{i,j+1/2}, \boldsymbol{\xi}_k, t_{n+1/2}) \right]
\end{aligned}
$$

其中 $\Delta x_i = (x_{i+1} - x_{i-1})/2$ 和 $\Delta y_j = (y_{j+1} - y_{j-1})/2$ 分别为矩形网格单元的长和高.

考虑到我们在计算 $\mathbf{c}_q$ 方向上的离散分布函数, 则式(4)改写为
$$
\begin{aligned}
\tilde{f}_{q} (\mathbf{x}_{i,j}, t_{n+1}) &= \tilde{f}_{q}^{+} (\mathbf{x}_{i,j}, t_{n}) + \frac{\Delta t}{\Delta x_i}\xi_{q,x}
\left[ f_q (\mathbf{x}_{i-1/2,j}, t_n + h) - f_q (\mathbf{x}_{i+1/2,j}, t_n + h) \right]\\
&\quad + \frac{\Delta t}{\Delta y_j}\xi_{q,y} \left[ f_q (\mathbf{x}_{i,j-1/2}, t_n + h) - f_q (\mathbf{x}_{i,j+1/2}, t_n + h) \right]
\end{aligned}
\tag{A14}
$$

在式(A14)中
$$
\boxed{
    \tilde{f}_q^+  (\mathbf{x}_{i,j}, t_{n})= \frac{4}{3} \bar{f}_{q}^{+} (\mathbf{x}_{i,j}, t_{n}) - \frac{1}{3} \tilde{f}_{q}  (\mathbf{x}_{i,j}, t_{n})
}
$$

并且界面点 $\mathbf{x}_f$ 在半时间步的 $f_q$ 为:
$$
\begin{aligned}
f_q (\mathbf{x}_f, t_n + h) &=
\left( 1-\frac{w_b}{2} \right) \bar{f}_{q}(\mathbf{x}_f, t_n + h) \\
&\quad + \frac{w_b}{2} f_q^{eq} ( \rho(\mathbf{x}_f, t_n + h) , \boldsymbol{u}(\mathbf{x}_f, t_n + h) )
\end{aligned}
$$

其中 $w_b = \Delta t / (2\tau + h)$. 别忘了 $h = \Delta t / 2$.


### Step 5: 更新宏观量

$$
\begin{aligned}
    \rho (\mathbf{x}_{i,j}, t_{n+1}) &= \sum_{q} \tilde{f}_{q} (\mathbf{x}_{f}, t_{n+1}) \\
    \boldsymbol{u}(\mathbf{x}_f, t_{n+1}) &= \sum_{q} \boldsymbol{\xi}_q \tilde{f}_{q} (\mathbf{x}_{f}, t_{n+1}) / \rho (\mathbf{x}_{i,j}, t_{n+1}) \\
\end{aligned}
\tag{A15}
$$

执行完式(A15)后, 我们就得到了第 n+1 步的流场密度 $\rho$ 和速度 $\boldsymbol{u}$, 便可回到 Step 1 进行下一个时间步的计算.

## Python code

感谢 AI 神力, 郭老师的代码被我用 Deepseek-V4.1-Flash-1214 改成了 python 版本的 [dugks_cavity.py](https://gist.github.com/Ives0721/1760d54feb6722a8602cc09d1738d465). 这样就不用编译也能边改边跑了.

下面是这个 python 代码的计算结果

![](dugks_cavity.png)
