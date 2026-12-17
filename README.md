# EITFWH

[中文](#中文) · [English](#english) | **[引用方式](#引用方式)** · **[Citation](#citation)**

---

## 中文

### 项目介绍

**EITFWH** 是一款基于 Ffowcs Williams–Hawkings（FW-H）方程的开源气动声学软件，用于预测非定常流动产生的声辐射与传播。软件支持单极子、偶极子和四极子声源的声场计算。

核心求解器采用 **C++** 编写，支持 **MPI 并行计算**。

### 引用方式

如果您在研究中使用了 **EITFWH** 或其修改版本，敬请在发表相关成果时引用以下论文。

> Wang Q, Shao M, Jiang H. Multi-DCU parallelization of the FW–H solver for aeroacoustic simulations[J]. *Computer Physics Communications*, 2026, **327**: 110284.<br>
> DOI [10.1016/j.cpc.2026.110284](https://doi.org/10.1016/j.cpc.2026.110284)

<details>
<summary>展开查看 BibTeX</summary>

```bibtex
@article{Wang2026EITFWH,
  author  = {Wang, Qixing and Shao, Mingyu and Jiang, Hanbo},
  title   = {{Multi-DCU} parallelization of the {FW--H} solver for aeroacoustic simulations},
  journal = {Computer Physics Communications},
  volume  = {327},
  pages   = {110284},
  year    = {2026},
  doi     = {10.1016/j.cpc.2026.110284}
}
```

</details>

### 项目文档

- [文档仓库](https://github.com/EITAeroacoustics/EITFWH-Doc)
- [环境搭建与开发说明（PDF）](https://github.com/EITAeroacoustics/EITFWH-Doc/blob/main/EITFWH_develop_note.pdf)
- [用户手册（PDF）](https://github.com/EITAeroacoustics/EITFWH-Doc/blob/main/EITFWH_userguide.pdf)

### 未来计划

- 在 Linux 环境下使用 **CMake** 管理项目
- 实现 **GPU/DCU 异构加速**
- 引入**多极子展开**等加速算法
- 开发 **2.5 维频域 FW-H** 求解器

### 加入我们

欢迎研究人员和工程师参与 EITFWH 的开发与应用。课题组招收博士生、博士后、访问学者、科研助理及实习生。

### 联系方式

- **维护人员**　王启星
- **开发人员**　王启星、邵明宇、姜汉博
- **团队主页**　<https://aeroacoustics.cn>
- **电子邮箱**　<hjiang@eitech.edu.cn>
- **通讯地址**　浙江省宁波市镇海区庄市街道同心路 568 号

### 更新内容

新增运行时选择求解模块的功能，支持以下计算模式。

- **三维（3D）**　时域、频域
- **二维（2D）**　频域

---

## English

### Project Overview

**EITFWH** is an open-source aeroacoustics solver based on the Ffowcs Williams–Hawkings (FW-H) equation. It predicts acoustic radiation and propagation from unsteady flows and supports calculations for monopole, dipole, and quadrupole sources.

The core solver is written in **C++** and uses **MPI** for parallel computing.

### Citation

If you use **EITFWH** or a modified version of the code in your research, please cite the following paper in any resulting publications.

> Qixing Wang, Mingyu Shao, and Hanbo Jiang. Multi-DCU parallelization of the FW–H solver for aeroacoustic simulations. *Computer Physics Communications* **327** (2026), 110284.<br>
> DOI [10.1016/j.cpc.2026.110284](https://doi.org/10.1016/j.cpc.2026.110284)

<details>
<summary>Show BibTeX</summary>

```bibtex
@article{Wang2026EITFWH,
  author  = {Wang, Qixing and Shao, Mingyu and Jiang, Hanbo},
  title   = {{Multi-DCU} parallelization of the {FW--H} solver for aeroacoustic simulations},
  journal = {Computer Physics Communications},
  volume  = {327},
  pages   = {110284},
  year    = {2026},
  doi     = {10.1016/j.cpc.2026.110284}
}
```

</details>

### Documentation

- [Documentation repository](https://github.com/EITAeroacoustics/EITFWH-Doc)
- [Environment setup and developer notes (PDF)](https://github.com/EITAeroacoustics/EITFWH-Doc/blob/main/EITFWH_develop_note.pdf)
- [User guide (PDF)](https://github.com/EITAeroacoustics/EITFWH-Doc/blob/main/EITFWH_userguide.pdf)

### Roadmap

- Manage the build process on Linux with **CMake**
- Implement **GPU/DCU acceleration**
- Introduce acceleration techniques such as **multipole expansion**
- Develop a **2.5D frequency-domain FW-H** solver

### Join Us

We welcome researchers and engineers interested in developing and applying EITFWH. Our group also welcomes applications from prospective PhD students, postdoctoral researchers, visiting scholars, research assistants, and interns.

### Contact

- **Maintainer** — Qixing Wang
- **Developers** — Qixing Wang, Mingyu Shao, Hanbo Jiang
- **Website** — <https://aeroacoustics.cn>
- **Email** — <hjiang@eitech.edu.cn>
- **Mailing address** — No. 568 Tongxin Road, Zhuangshi Street, Zhenhai District, Ningbo, Zhejiang, China

### Updates

Users can now select the solver module at runtime.

- **3D** — Time-domain and frequency-domain solvers
- **2D** — Frequency-domain solver
