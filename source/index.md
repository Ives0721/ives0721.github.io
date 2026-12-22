---
comments: false
---

<link rel="stylesheet" href="/uploads/home.css">

<!--
  本页由 scripts/home-tags.js 里的自定义 Tag 生成，改文字只需要改下面 YAML 里的值。
  规则：含「冒号+空格」的值要加引号；日期写成 "2026.12"；想加图标就在
  scripts/_home-tags/icons/ 下加同名 .njk 后用 icon: 文件名 引用。
-->

{% home_hero %}
no: "01"
en: Introduction
cn: 关于我
hello: "Hello, I'm"
name: Ives0721
tagline: Coding · Gaming · Reading / Learning · Walking around
intro: |
  FPS 和 MOBA 的菜鸡爱好者。
  爱刷刷B站。
  偶尔还关注下时事热点和科技论文。
profile:
  avatar: /uploads/avatar_80932605.jpg
  name: Ives0721
  role: Student · SYSU
  chips: [流体力学, 颗粒流, 格子Boltzmann方法, 多尺度建模]
  status: 快年末啦，赶紧把事情干完那就最好啦！
  status_cite: My Status
  affil: [SYSU, "Guangdong, China"]
{% endhome_hero %}

{% home_posts %}
no: "02"
en: Recent blog
cn: 最新博客
updated: "2026.12"
items:
  - date: "2026.12.16"
    tag: DUGKS
    title: 【笔记】离散统一气体动理论 (低速等温流动)
    url: /2026/12/16/DUGKS-NOTE/
    excerpt: 这是自己学习离散统一气体动理论 (Discrete Unified Gas Kinetic Scheme) 的一点点笔记, 兜兜转转也拖了很久. 这次总算把它整理上来了. 虽然只涉及和最简单的 LBM 一样的场景, 但好歹做个备忘.
  - date: "2026.11.04"
    tag: MesoFD
    title: 【笔记】MesoFD - 基于平衡态的有限差分LBM
    url: /2026/11/04/LBM-MesoFD-2026
    excerpt: Shi et al. 的 MesoFD 格式. 主要是把自己感兴趣的 “Navier-Stokes 方程的构造” 部分内容摘录了出来
{% endhome_posts %}

{% home_pubs %}
no: "03"
en: As a researcher ...
cn: 作为研究者 ...
updated: "2026.12"
id: publications
me: [Yunjin Huang, Y.J. Huang]
items:
  - flag: First author
    title: "Role of boundary slip in silo discharge: Insights from lattice Boltzmann modeling of dense granular flows"
    url: https://doi.org/10.1103/kxvj-448k
    authors: [Yunjin Huang, Gengchao Yang, Lu Jing, QingHe Yao]
    journal: Physical Review E
    detail: Vol 114 (Issue 6), Pages 065406 · 2026
    links:
      DOI: https://doi.org/10.1103/kxvj-448k
      WEB: https://ives0721.github.io/LBGrain-SlipSilo-PRE/
  - title: "Determinants of olfactory cleft targeting in intranasal aerosol delivery: a combined computational and experimental study"
    url: https://doi.org/10.1007/s00405-026-10361-2
    authors: [Shuo Wu, Yunjin Huang, Weiyuan Chen, Qinghe Yao, Qintai Yang, Gengchao Yang, Lelun Jiang]
    journal: European Archives of Oto-Rhino-Laryngology
    detail: Vol 283 (Issue 9), Pages 5777-5789 · 2026
    links:
      DOI: https://doi.org/10.1007/s00405-026-10361-2
      ShareIt: https://rdcu.be/fniot
  - flag: Conference
    title: "LBGrain: An efficient multiscale lattice Boltzmann model for granular flows"
    url: https://doi.org/10.1051/epjconf/202534009012
    authors: [Y.J. Huang, T. Wang, G.C. Yang, L. Jing, C.Y. Kwok, Y.D. Sobral]
    journal: Powders & Grains 2025
    detail: EPJ Web of Conferences 340, 09012 (2025)
    links:
      DOI: https://doi.org/10.1051/epjconf/202534009012
      PDF: https://www.epj-conferences.org/articles/epjconf/pdf/2025/25/epjconf_PnG2025_09012.pdf
  - title: "Frictional boundary condition for lattice Boltzmann modelling of dense granular flows"
    url: https://doi.org/10.1017/jfm.2023.782
    authors: [G.C. Yang, Y.J. Huang, Y. Lu, C.Y. Kwok, Y.D. Sobral, Q.H. Yao]
    journal: Journal of Fluid Mechanics
    detail: Vol 973, Pages A21 · 2023
    links:
      DOI: https://doi.org/10.1017/jfm.2023.782
      WEB: https://www.researchgate.net/publication/374759760_Frictional_boundary_condition_for_lattice_Boltzmann_modelling_of_dense_granular_flows
{% endhome_pubs %}

{% home_socials %}
items:
  - icon: researchgate
    label: ResearchGate
    handle: Yunjin Huang
    desc: Papers, citations & collaborations
    url: https://www.researchgate.net/profile/Yunjin_Huang2?ev=hdr_xprf
  - icon: github
    label: GitHub
    handle: Ives0721
    desc: Code, notes & side projects
    url: https://github.com/ives0721
{% endhome_socials %}
