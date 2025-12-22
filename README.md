# Bi-Partition Four-Branch Tree CTS

![Language](https://img.shields.io/badge/language-Python-blue.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)
![Conference](https://img.shields.io/badge/SOCC-2025-orange.svg)

## 📖 Introduction

This repository contains the Python implementation of the Clock Tree Synthesis (CTS) framework proposed in our paper: **"Bi-Partition Four-Branch Tree: Topologies for Sub-10ps Skew with Co-Optimized Latency Buffer"**.

This project was originally developed for the **2024 China Postgraduate IC Innovation Competition · EDA Elite Challenge (2024年中国研究生创”芯“大赛·EDA精英挑战赛)**, participating in the "Digital Circuit Clock Tree Synthesis" track.

Our solution addresses the critical trilemma in modern CTS—minimizing skew, latency, and buffer count simultaneously—by introducing a novel hierarchical topology and optimization strategy.

## 🏆 Competition Background

* **Contest:** 2024 EDA Elite Challenge (National University Student Integrated Circuit Innovation and Entrepreneurship Competition)
* **Track:** Digital Circuit Clock Tree Synthesis
* **Benchmarks:** Industrial benchmarks (100K-200K flip-flops) provided by Chipmunk Inc. 

## 🚀 Key Features

This framework enables **<10ps global skew** without sacrificing routability or power efficiency through the following innovations:

### 1. Bi-Partition Four-Branch H-like Tree Topology
We propose a hierarchical structure that combines bottom-up clustering with top-down path merging:
* **Bi-partitioning:** The layout is recursively divided into symmetric regions based on clock source coordinates.
* **Four-branch Fan-out:** Critical node buffers fan out to four branches to ensure structural symmetry.

### 2. Bottom-Up Greedy Clustering (GSR)
* **Greedy Clustering:** Iteratively selects flip-flops to form clusters, maximizing buffer fan-out efficiency.
* **Buffer Re-positioning:** Reduces local skew by adjusting buffer positions based on Manhattan distance constraints.
* **Overlap Removal:** Uses geometric Boolean operations to legalize buffer placement without degrading timing.

### 3. Top-Down Latency Optimization
* **Long Path Buffer Insertion:** A look-up table based approach to insert the optimal number of buffers on long paths to minimize delay.
* **Symmetric Path Merging:** Eliminates redundant buffers by merging symmetric paths during tree construction.

## 🛠️ Requirements

* Python 3.8+
```
pip install numpy==1.19.5 -i https://pypi.tuna.tsinghua.edu.cn/simple
pip install matplotlib==3.3.4 -i https://pypi.tuna.tsinghua.edu.cn/simple
pip install shapely -i https://pypi.tuna.tsinghua.edu.cn/simple
pip install scikit_learn -i https://pypi.tuna.tsinghua.edu.cn/simple
pip install scipy -i https://pypi.tuna.tsinghua.edu.cn/simple
```

## 🏃 Usage

### 1. Data Preparation
Ensure your input files (DEF/LEF) are placed in the `benchmarks/` directory.

### 2. Running Synthesis
To run the CTS algorithm on a specific benchmark case:

### 3. Verification
The output can be verified using the competition's evaluation scripts or standard timing analysis tools.

## 📝 Citation
If you find this work helpful in your research, please cite our paper published in the **2025 IEEE 38th International System-on-Chip Conference (SOCC)**:
```
@inproceedings{liu2025bipartition,
  title={Bi-Partition Four-Branch Tree: Topologies for Sub-10ps Skew with Co-Optimized Latency Buffer},
  author={Liu, Runkan and Yang, Junwei and Guo, Jingjing},
  booktitle={2025 IEEE 38th International System-on-Chip Conference (SOCC)},
  year={2025},
  doi={10.1109/SOCC66126.2025.11235375}
}
```

## 📄 License
This project is licensed under the MIT License - see the LICENSE file for details.
