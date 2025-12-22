import sys
import numpy as np
import matplotlib.pyplot as plt
from read_problem_def import *
from read_constants import *
import math
from collections import defaultdict, deque
from multiprocessing import Pool
import time
import random
import re
import pickle
from scipy.spatial import KDTree
import pandas as pd
from functools import wraps

from sklearn.cluster import MiniBatchKMeans

import matplotlib.pyplot as plt

plt.rcParams['font.family'] = ['sans-serif']
plt.rcParams['font.sans-serif'] = ['SimHei']
plt.rcParams['font.size']=14

# 设置文件夹路径
folder_path = '服务器文件4/服务器文件4/case2'

# 读取约束参数
unit_r, unit_c, max_rc, max_fanout, buf_delay = load_constants_from_folder(folder_path)
max_fanout = int(max_fanout)
buf_delay = float(buf_delay)
data = read_problem_def(folder_path)
diearea, BUF_SIZE, FF_SIZE, FF_COUNT, FF_NAME, FF_POS, CLK_pos, ffs = get_data(folder_path)
die_width, die_height = diearea[2]
print('CLK_pos:', CLK_pos)
print('FF数量:', FF_COUNT)
print('FF_SIZE:', FF_SIZE)
print('BUF_SIZE:', BUF_SIZE)
print('BUF_DELAY:', buf_delay)
print('MAX_FANOUT:', max_fanout)
print('MAX_RC:', max_rc)
print('0.69*rc/2: ', 0.69 * unit_c * unit_r / 2)



class ClockTreeNode:
    def __init__(self, name, position, tree=None):
        self.name = name  # 节点名称
        self._position = position  # 节点的位置，形式为 (x, y)
        self.children = {}  # 存储子节点和对应的边权重（曼哈顿距离）
        self.fanout = 0  # 初始化 fanout（度出边的数量）
        self.net_rc = 0.0  # 初始化 net_rc（净 RC 值）
        self.delay = 0.0  # 节点的总延迟（从时钟源到该节点）
        self.tree = tree  # 引用所属的 ClockTree

    @property
    def position(self):
        return self._position

    @position.setter
    def position(self, new_position):
        self._position = new_position
        if self.tree:
            self.tree.node_position_updated(self.name)

class ClockTree:
    def __init__(self, unit_r, unit_c):
        self.nodes = {}  # 存储所有节点
        self.parents = {}  # 存储节点的父节点
        self.unit_r = unit_r  # 从文件读取的 unit_r
        self.unit_c = unit_c  # 从文件读取的 unit_c
        self.max_rc = max_rc  # 最大允许的 RC 值

    def auto_update(method):
        """
        装饰器，用于在执行修改树结构的方法后自动调用 initialize_tree。
        """
        @wraps(method)
        def wrapper(self, *args, **kwargs):
            result = method(self, *args, **kwargs)
            self.initialize_tree()
            return result
        return wrapper

    # 将所有节点坐标转换为整型
    def trans_pos_int(self):
        for node in self.nodes.values():
            x, y = node.position
            node.position = (int(x), int(y))

    # 重新计算距离和相关属性
    def re_calculate_dis(self, root_nodes):
        """
        计算每个节点的延迟，从给定的根节点开始。
        根据父节点名称是否以 'BUF' 开头，决定是否添加 buf_delay。
        """
        queue = deque(root_nodes)
        while queue:
            node_name = queue.popleft()
            node = self.nodes[node_name]

            for child_name, distance in node.children.items():
                child_node = self.nodes[child_name]
                net_delay = self.net_delay(distance)

                # 检查父节点名称是否以 'BUF' 开头
                if node_name.startswith("BUF"):
                    child_node.delay = node.delay + buf_delay + net_delay
                    queue.append(child_name)
                else:
                    child_node.delay = node.delay + net_delay
                    queue.append(child_name)

    # @auto_update
    def add_node(self, name, position):
        if name not in self.nodes:
            self.nodes[name] = ClockTreeNode(name, position, tree=self)
            # print(f"添加节点 {name}，位置: {position}")
        else:
            print(f"节点 {name} 已存在！")

    # @auto_update
    def remove_node(self, name):
        if name in self.nodes:
            # 删除该节点的子节点的父节点记录
            for child in list(self.nodes[name].children.keys()):
                self.parents.pop(child, None)
            # 删除该节点的父节点信息
            self.parents.pop(name, None)
            # 删除该节点
            del self.nodes[name]
            # print(f"删除节点 {name}。")

            # 从其他节点的子节点中删除与该节点的连接
            for parent in self.nodes.values():
                if name in parent.children:
                    del parent.children[name]
        else:
            print(f"节点 {name} 不存在！")

    # @auto_update
    def add_edge(self, u, v):
        if u in self.nodes and v in self.nodes:
            # 如果边已存在，避免重复添加
            if v in self.nodes[u].children:
                print(f"边 {u} -> {v} 已存在，跳过添加。")
                return

            # 计算曼哈顿距离作为边的权重
            distance = self.MD_Dis(self.nodes[u].position, self.nodes[v].position)
            self.nodes[u].children[v] = distance  # 记录子节点和距离
            self.parents[v] = u  # 记录 v 的父节点

            # 更新net_rc
            self.nodes[u].net_rc = self.compute_net_rc(u)

            # 更新 fanout 属性（增加度出的边数量）
            self.nodes[u].fanout += 1

            # print(f"添加边 {u} -> {v}，距离: {distance}")
        else:
            print(f"节点 {u} 或 {v} 不存在")

    # @auto_update
    def remove_edge(self, u, v):
        if u in self.nodes and v in self.nodes[u].children:
            del self.nodes[u].children[v]
            self.nodes[u].fanout -= 1

            # 更新net_rc
            self.nodes[u].net_rc = self.compute_net_rc(u)

            self.parents.pop(v, None)
            # print(f"删除边 {u} -> {v}。")
        else:
            print(f"边 {u} -> {v} 不存在")

    def node_position_updated(self, name):
        """
        当节点的位置被更新时，重新计算父节点的 net_rc 和该节点子节点的 delay
        """
        # print(f"\n节点 {name} 的位置已更新为 {self.nodes[name].position}")

        # 获取该节点的父节点
        if name in self.parents:
            parent_name = self.parents[name]
            parent_node = self.nodes[parent_name]
            node = self.nodes[name]

            # 重新计算父节点到该节点的边权重（曼哈顿距离）
            distance = self.MD_Dis(parent_node.position, node.position)
            parent_node.children[name] = distance
            # print(f"更新边 {parent_name} -> {name}，距离: {distance}")

            # 重新计算父节点的 net_rc
            parent_node.net_rc = self.compute_net_rc(parent_name)
            # print(f"更新父节点 {parent_name} 的 net_rc: {parent_node.net_rc:.3f}")
        else:
            print(f"节点 {name} 没有父节点。")

        # 获取该节点的所有子节点并更新它们的 delay d
        node = self.nodes[name]
        for child_name, distance in node.children.items():
            child_node = self.nodes[child_name]

            # 重新计算该节点到子节点的边权重（曼哈顿距离）
            new_distance = self.MD_Dis(node.position, child_node.position)
            node.children[child_name] = new_distance
            # print(f"更新边 {name} -> {child_name}，距离: {new_distance}")

            # 根据父节点名称是否以 'BUF' 开头，决定是否添加 buf_delay
            if name.startswith("BUF"):
                child_node.delay = node.delay + buf_delay + self.net_delay(new_distance)
            else:
                child_node.delay = node.delay + self.net_delay(new_distance)

        # 更新该节点的net_rc
        self.nodes[name].net_rc = self.compute_net_rc(name)
        # 更新该节点的delay


    # 计算曼哈顿距离
    def MD_Dis(self, pos1, pos2):
        """计算曼哈顿距离"""
        return abs(pos1[0] - pos2[0]) + abs(pos1[1] - pos2[1])

    # 获取某节点到子节点的平均延时，这里用D^2代表延时
    def get_avg_dis_of_children(self, node_name):
        sum_dis = []
        for child_name in self.nodes[node_name].children.keys():
            sum_dis.append(math.pow(self.MD_Dis(self.nodes[node_name].position, self.nodes[child_name].position), 2))
        # print(f"FF间的skew:{0.69*unit_c*unit_r*0.5*(np.max(sum_dis)-np.min(sum_dis))}")
        return np.max(sum_dis) # np.mean(max(sum_dis) + min(sum_dis))
    def has_edge(self, u, v):
        if u in self.nodes and v in self.nodes[u].children:
            return True
        return False

    # 获取节点的深度
    def get_depth(self, node_name):
        depth = 0
        current = node_name
        while current in self.parents:  # 向上查找父节点，直到根节点
            current = self.parents[current]
            depth += 1
        return depth

    # 获取某个节点的子节点
    def get_children(self, node_name):
        if node_name in self.nodes:
            return self.nodes[node_name].children
        else:
            print(f"节点 {node_name} 不存在！")
            return None

    # 获取某个边的权重 (u -> v)
    def get_edge_weight(self, u, v):
        if u in self.nodes and v in self.nodes[u].children:
            return self.nodes[u].children[v]
        else:
            print(f"边 {u} -> {v} 不存在")
            return None

    # 获取某个节点的 fanout（度出边的数量）
    def get_fanout(self, node_name):
        if node_name in self.nodes:
            return self.nodes[node_name].fanout
        else:
            print(f"节点 {node_name} 不存在")
            return None


    def compute_net_rc(self, node_name):
        """
        动态计算节点的 net_rc，确保其为所有出边权重的总和。
        """
        if node_name in self.nodes:
            node = self.nodes[node_name]
            net_rc = 0.0
            for Dis in node.children.values():
                k = 0.5 * math.pow(Dis, 2)
                net_rc += self.unit_r * self.unit_c * k
            # print(f"节点 {node_name} 的 net_rc: {net_rc:.3f}")  # 可根据需要取消注释
            return net_rc
        else:
            print(f"节点 {node_name} 不存在")
            return None

    # 计算网络延迟
    def net_delay(self, Dis):
        """计算网络延迟"""
        return 0.69 * 0.5 * self.unit_r * self.unit_c * math.pow(Dis, 2)

    # 获取几何中心
    def cal_center(self, positions):
        positions = np.array(positions)
        return np.mean(positions, axis=0)

    # 计算最大允许距离，以满足 net_rc <= max_rc
    def max_allowed_distance(self):
        return math.sqrt(2 * self.max_rc / (self.unit_r * self.unit_c))

    # 获取所有节点的位置信息
    def get_positions(self):
        return {name: node.position for name, node in self.nodes.items()}

    # 绘制局部树结构
    def draw_tree(self, node_name):
        plt.figure(figsize=(8, 6))
        for v in self.nodes[node_name].children.keys():
            x1, y1 = self.nodes[node_name].position
            x2, y2 = self.nodes[v].position
            plt.plot([x1, x2], [y1, y2], 'k-', linewidth=0.5, color='red')
        # for name, (x, y) in pos.items():
        #     plt.scatter(x, y, s=100, color='blue')
        #     plt.text(x, y, name, fontsize=12, ha='right', va='bottom')
        plt.xlabel("X")
        plt.ylabel("Y")
        plt.title("Clock Tree Structure")
        plt.grid(True)
        plt.show()

    # 计算所有节点的 net_rc 和延迟
    def initialize_tree(self):
        # 找到所有根节点（没有父节点的节点）
        root_nodes = [n for n in self.nodes if n not in self.parents]
        self.re_calculate_dis(root_nodes)

    # 打印所有节点的详细信息
    def print_nodes_info(self):
        print("\n当前所有节点的属性信息：")
        for name, node in self.nodes.items():
            print(f"节点名称: {name}")
            print(f"  位置: {node.position}")
            print(f"  fanout: {node.fanout}")
            print(f"  net_rc: {node.net_rc:.3f}")
            print(f"  delay: {node.delay:.3f}")
            print(f"  子节点: {list(node.children.keys())}")
            print("-" * 40)


def plot_BUF_nodes_level(F, buf_name_list, diearea, level):
    """
    绘制时钟树 F 中所有名称在 buf_name_list 中的 BUF 节点，按节点的 'position' 属性定位，并绘制 diearea 边框。

    参数：
    - F (ClockTree): 包含节点和边的 ClockTree 实例。每个要绘制的节点必须是 ClockTreeNode 的实例，
                    并且具有 'position' 属性，格式为 (x, y)。
    - buf_name_list (list): 包含要绘制的 BUF 节点名称的列表。
    - diearea (list of list/tuple): 表示 die 边框的四个顶角坐标，格式为 [[x1, y1], [x2, y2], [x3, y3], [x4, y4]]。

    功能：
    - 查找所有名称在 buf_name_list 中的 BUF 节点。
    - 按其 'position' 属性绘制这些节点，并高亮显示。
    - 在图中绘制 diearea 边框。
    - 如果没有符合条件的节点，输出提示信息。
    - 输出缺少或无效 'position' 属性的节点信息。

    返回：
    - 无（直接显示图形）
    """
    # 将 buf_name_list 转换为集合以提高查找效率
    buf_name_set = set(buf_name_list)

    # 创建 buf_nodes 列表，包含名称在 buf_name_set 中的所有 BUF 节点
    buf_nodes = [(node_name, F.nodes[node_name]) for node_name in buf_name_set if node_name.startswith('BUF') and node_name in F.nodes]

    if not buf_nodes:
        print("图中没有名称在 buf_name_list 中且以 'BUF' 开头的节点。")
        return

    x_coords = []
    y_coords = []
    invalid_nodes = []

    for node_name, node in buf_nodes:
        position = node.position
        # 检查 position 是否为有效的 (x, y) 坐标
        if isinstance(position, (list, tuple, np.ndarray)) and len(position) == 2:
            x, y = position
            x_coords.append(x)
            y_coords.append(y)
        else:
            invalid_nodes.append(node_name)

        # 检查是否连接到子节点
        if F.nodes[node_name].children:
            child_node_name = next(iter(F.nodes[node_name].children.keys()))
            # print(f"{node_name}子节点是FF，第一个子节点为{child_node_name}")
        else:
            print(f" - {node_name} 没有连接到任何节点，该BUF可能有问题")

    # 输出缺少或无效 'position' 属性的节点信息
    if invalid_nodes:
        print("以下节点缺少或具有无效的 'position' 属性，无法绘制：")
        for node in invalid_nodes:
            print(f" - {node}")

    # 检查是否有有效的位置数据
    if not x_coords or not y_coords:
        print("没有有效的 'position' 属性可用于绘制。")
        return

    # 创建绘图
    plt.figure(figsize=(10, 8))

    # 绘制 diearea 边框
    diearea = np.array(diearea)
    # 确保 diearea 有四个顶点
    if diearea.shape[0] != 4 or diearea.shape[1] != 2:
        print("diearea 的格式不正确，应该是四个顶点的坐标。")
    else:
        # 关闭多边形的循环连接
        diearea = np.vstack([diearea, diearea[0]])
        plt.plot(diearea[:, 0], diearea[:, 1], 'b-', linewidth=2, label='Die Area')

    # 绘制 'BUF' 节点
    plt.scatter(x_coords, y_coords, s=10, c='grey', label='BUF 节点', zorder=3)

    # 设置标题
    plt.title(f"时钟树中{level}层级的 'BUF' 节点")

    # 设置坐标轴范围（根据节点位置和 diearea 自动调整）
    all_x = list(x_coords) + list(diearea[:, 0] if diearea.shape[0] >= 4 else [])
    all_y = list(y_coords) + list(diearea[:, 1] if diearea.shape[0] >= 4 else [])
    margin = 10  # 根据需要调整边距
    if all_x and all_y:
        plt.xlim(min(all_x) - margin, max(all_x) + margin)
        plt.ylim(min(all_y) - margin, max(all_y) + margin)

    # 关闭坐标轴
    plt.axis('off')

    # 添加图例
    # plt.legend()

    # 生成等间距的网格线位置
    num_grid_lines = 8  # 你希望的网格线数量

    # 使用 linspace 生成网格线位置（包括起点和终点）
    y_positions = np.linspace(0, diearea[2][1], 2*num_grid_lines + 1)
    x_positions = np.linspace(0, diearea[2][0], num_grid_lines + 1)

    # 添加自定义水平网格线
    for y_pos in y_positions:
        plt.axhline(y=y_pos, color='k', linestyle='--', linewidth=1)

    # 添加自定义垂直网格线
    for x_pos in x_positions:
        plt.axvline(x=x_pos, color='k', linestyle='--', linewidth=1)

    # 显示图形
    plt.show()


def plot_BUF_nodes_all(F, diearea):
    """
    绘制时钟树 F 中所有以 'BUF' 开头的节点，按节点的 'position' 属性定位，并绘制 diearea 边框。
    同时，仅打印和绘制 BUF 节点之间的连接关系。

    参数：
    - F (ClockTree): 包含节点和边的 ClockTree 实例。每个要绘制的节点必须是 ClockTreeNode 的实例，
                    并且具有 'position' 属性，格式为 (x, y)。
    - diearea (list of list/tuple): 表示 die 边框的四个顶角坐标，格式为 [[x1, y1], [x2, y2], [x3, y3], [x4, y4]]。
    - level (str/int): 用于图标题中表示层级的参数。

    功能：
    - 自动查找所有以 'BUF' 开头的节点。
    - 按其 'position' 属性绘制这些节点，并高亮显示。
    - 绘制 BUF 节点之间的连接关系。
    - 在图中绘制 diearea 边框。
    - 打印 BUF 节点之间的连接关系。
    - 如果没有符合条件的节点，输出提示信息。
    - 输出缺少或无效 'position' 属性的节点信息。

    返回：
    - 无（直接显示图形）
    """
    # 自动识别所有以 'BUF' 开头的节点
    buf_nodes = [(node_name, node) for node_name, node in F.nodes.items() if node_name.startswith('BUF')]

    if not buf_nodes:
        print("图中没有以 'BUF' 开头的节点。")
        return

    x_coords = []
    y_coords = []
    invalid_nodes = []
    buf_connections = {}  # 存储 BUF 节点之间的连接关系

    for node_name, node in buf_nodes:
        position = node.position
        # 检查 position 是否为有效的 (x, y) 坐标
        if isinstance(position, (list, tuple, np.ndarray)) and len(position) == 2:
            x, y = position
            x_coords.append(x)
            y_coords.append(y)
        else:
            invalid_nodes.append(node_name)

        # 获取 BUF 节点的子节点，仅保留连接到其他 BUF 节点的连接
        children = F.get_children(node_name)
        if children is None:
            buf_connections[node_name] = []
            continue

        connected_buf_nodes = [child for child in children if child.startswith('BUF') and child in F.nodes]
        buf_connections[node_name] = connected_buf_nodes

    # 输出缺少或无效 'position' 属性的节点信息
    if invalid_nodes:
        print("以下 BUF 节点缺少或具有无效的 'position' 属性，无法绘制：")
        for node in invalid_nodes:
            print(f" - {node}")

    # 检查是否有有效的位置数据
    if not x_coords or not y_coords:
        print("没有有效的 'position' 属性可用于绘制。")
        return

    # 创建绘图
    plt.figure(figsize=(10, 8))

    # 绘制 diearea 边框
    diearea = np.array(diearea)
    # 确保 diearea 有四个顶点
    if diearea.shape[0] != 4 or diearea.shape[1] != 2:
        print("diearea 的格式不正确，应该是四个顶点的坐标。")
    else:
        # 关闭多边形的循环连接
        diearea_closed = np.vstack([diearea, diearea[0]])
        plt.plot(diearea_closed[:, 0], diearea_closed[:, 1], 'b-', linewidth=2, label='Die Area')

    # 绘制 'BUF' 节点
    plt.scatter(x_coords, y_coords, s=10, c='grey', label='BUF 节点', zorder=3)

    # 绘制 BUF 节点之间的连接关系
    already_drawn = set()  # 用于避免重复绘制连接线
    for buf_name, connected_bufs in buf_connections.items():
        buf_node = F.nodes[buf_name]
        buf_pos = buf_node.position
        if not (isinstance(buf_pos, (list, tuple, np.ndarray)) and len(buf_pos) == 2):
            continue  # 跳过无效的位置

        buf_x, buf_y = buf_pos

        for connected_buf in connected_bufs:
            # 避免重复绘制（因为连接可能是双向的）
            connection = tuple(sorted([buf_name, connected_buf]))
            if connection in already_drawn:
                continue
            already_drawn.add(connection)

            if connected_buf not in F.nodes:
                print(f"连接的 BUF 节点 {connected_buf} 不存在于图中，跳过。")
                continue
            connected_node = F.nodes[connected_buf]
            connected_pos = connected_node.position
            if not (isinstance(connected_pos, (list, tuple, np.ndarray)) and len(connected_pos) == 2):
                print(f"BUF 节点 {connected_buf} 具有无效的 'position' 属性，无法绘制连接线。")
                continue
            connected_x, connected_y = connected_pos

            plt.plot([buf_x, connected_x], [buf_y, connected_y], 'b--', linewidth=1.5)

    # 打印 BUF 节点之间的连接关系
    print(f"BUF 节点之间的连接关系：")
    for buf_name, connected_bufs in buf_connections.items():
        if connected_bufs:
            pass
            # print(f" - {buf_name} 连接到: {', '.join(connected_bufs)}")
        else:
            if F.nodes[buf_name].children:
                child_node_name = next(iter(F.nodes[buf_name].children.keys()))
                # print(f"{buf_name}子节点是FF，第一个FF为{child_node_name}")
            else:
                print(f" - {buf_name} 没有连接到任何节点，该BUF可能有问题")

    # 设置标题
    plt.title(f"时钟树 'BUF' 节点及其BUF连接关系")

    # 设置坐标轴范围（根据节点位置和 diearea 自动调整）
    if diearea.shape[0] >= 4 and diearea.shape[1] == 2:
        all_x = list(x_coords) + list(diearea[:, 0])
        all_y = list(y_coords) + list(diearea[:, 1])
    else:
        all_x = list(x_coords)
        all_y = list(y_coords)
    margin = 10  # 根据需要调整边距
    if all_x and all_y:
        plt.xlim(min(all_x) - margin, max(all_x) + margin)
        plt.ylim(min(all_y) - margin, max(all_y) + margin)

    # 关闭坐标轴
    plt.axis('off')

    # 添加图例
    # plt.legend()

    # 显示图形
    plt.show()


def calculate_unit_direction_vector(pointA, pointB):
    """
    计算从点A指向点B的方向向量和单位方向向量。

    参数:
    pointA (array-like): 点A的坐标，如 [x1, y1]
    pointB (array-like): 点B的坐标，如 [x2, y2]

    返回:
    tuple: 方向向量和单位方向向量
    """
    pointA = np.array(pointA)
    pointB = np.array(pointB)

    # 计算方向向量
    direction = pointB - pointA

    # 计算向量的长度（模）
    magnitude = np.linalg.norm(direction)

    # 归一化方向向量（单位向量）
    if magnitude != 0:
        unit_direction = direction / magnitude
    else:
        unit_direction = np.array([0, 0])  # 避免除以零

    return unit_direction, magnitude


def calculate_delays(F, buf_delay, root_nodes):
    """
    计算每个节点的延迟，从给定的根节点开始
    """
    queue = deque(root_nodes)
    for root_node in root_nodes:
        F.nodes[root_node].delay = 0  # 根节点的延迟为 0

    while queue:
        node_name = queue.popleft()
        node = F.nodes[node_name]

        for child_name, distance in node.children.items():
            child_node = F.nodes[child_name]
            distance = F.MD_Dis(node.position, child_node.position)
            net_delay = F.net_delay(distance)

            # 仅当父节点名称以 "BUF" 开头时，才添加 buf_delay
            if node_name.startswith("BUF"):
                child_node.delay = node.delay + buf_delay + net_delay
            else:
                child_node.delay = node.delay + net_delay

            queue.append(child_name)

def get_latency_statistics(F):
    """
    计算所有 FF 的延迟统计信息
    """
    ff_delays = [node.delay for name, node in F.nodes.items() if 'FF' in name]
    max_latency = max(ff_delays)
    min_latency = min(ff_delays)
    avg_latency = sum(ff_delays) / len(ff_delays)
    skew = max_latency - min_latency
    return max_latency, min_latency, avg_latency, skew


def FF_pos_trans(pos, FF_size=FF_SIZE):
    width, height = FF_size
    pos[:, 0] += width / 2
    pos[:, 1] += height / 2
    return pos


def print_buf_clk_info(F):
    """
    打印时钟树中所有 BUF 和 CLK 节点的 fanout、net_rc 和 depth 信息
    """
    for node_name in F.nodes:
        # 仅打印包含 'BUF' 或 'CLK' 的节点信息
        if 'BUF' in node_name or 'CLK' in node_name:
            fanout = F.nodes[node_name].fanout
            net_rc = F.nodes[node_name].net_rc
            depth = F.get_depth(node_name)
            print(f"节点 {node_name}: fanout = {fanout}, net_rc = {net_rc:.3f}, depth = {depth}")

            # 检查是否有节点的 fanout 或 net_rc 超过约束
            if fanout > max_fanout:
                print(f"节点 {node_name} 的 fanout 超过约束: {fanout} > {max_fanout}")
            if net_rc > max_rc:
                print(f"节点 {node_name} 的 net_rc 超过约束: {net_rc:.3f} > {max_rc}")


def plot_optimization_curve(optimization_history):
    """
    绘制优化曲线，展示 skew 随迭代次数的变化
    """
    iterations = [item[0] for item in optimization_history]
    skews = [item[1] for item in optimization_history]

    plt.figure()
    plt.plot(iterations, skews, marker='o')
    plt.xlabel('Optimization Iteration')
    plt.ylabel('Skew (ns)')
    plt.title('Skew Optimization Curve')
    plt.grid(True)
    plt.show()


def write_solution_def(F, diearea, FF_SIZE, BUF_SIZE, CLK_pos, filename='solution.def'):
    """
    根据时钟树结构生成 solution.def 文件，不在 COMPONENTS 中包含 CLK，但在 NETS 中包含 CLK。
    FF 和 BUF 的位置需要从中心坐标转换为左下角坐标，使用它们的尺寸。
    """
    with open(filename, 'w') as f:
        # 写入头部信息
        f.write('UNITS DISTANCE MICRONS 1000 ;\n')
        f.write(f'DIEAREA ( {int(diearea[0][0])} {int(diearea[0][1])} ) ( {int(diearea[1][0])} {int(diearea[1][1])} ) ( {int(diearea[2][0])} {int(diearea[2][1])} ) ( {int(diearea[3][0])} {int(diearea[3][1])} ) ;\n')
        f.write(f'FF ( {int(FF_SIZE[0])} {int(FF_SIZE[1])} ) ;\n')
        f.write(f'BUF ( {int(BUF_SIZE[0])} {int(BUF_SIZE[1])} ) ;\n')
        f.write(f'CLK ( {int(CLK_pos[0])} {int(CLK_pos[1])} ) ;\n')

        # 写入 COMPONENTS 部分，不包括 CLK
        component_nodes = [node for node in F.nodes.values() if node.name != 'CLK']
        num_components = len(component_nodes)
        f.write(f'COMPONENTS {num_components} ;\n')
        for node in component_nodes:
            if node.name.startswith('FF'):
                # 将中心坐标转换为左下角坐标
                x = int(node.position[0] - FF_SIZE[0] / 2)
                y = int(node.position[1] - FF_SIZE[1] / 2)
                f.write(f'- {node.name} FF ( {x} {y} ) ;\n')
            elif node.name.startswith('BUF'):
                # 将中心坐标转换为左下角坐标
                x = int(node.position[0] - BUF_SIZE[0] / 2)
                y = int(node.position[1] - BUF_SIZE[1] / 2)
                f.write(f'- {node.name} BUF ( {x} {y} ) ;\n')
        f.write('END COMPONENTS ;\n')

        # 写入 NETS 部分，包括 CLK 的连接
        net_count = sum(1 for node in F.nodes.values() if len(node.children) > 0)
        f.write(f'NETS {net_count} ;\n')
        for node_name, node in F.nodes.items():
            if len(node.children) > 0:
                if node_name == 'CLK':
                    net_name = 'net_clk'
                else:
                    net_name = f'net_{node_name.lower()}'
                sinks = ' '.join(node.children.keys())
                f.write(f'- {net_name} ( {node_name} ) ( {sinks} ) ;\n')
        f.write('END NETS ;\n')


def Best_N_of_BUF(d, die_w, die_h, r, c, max_rc, buf_delay):
    """
    根据给定的曼哈顿距离 d 计算最优的缓冲器数量 N 以降低latency。

    参数:
        d (int): 曼哈顿距离
        die_w (int): 版图的宽度
        die_h (int): 版图的高度
        r (float): 线路电阻
        c (float): 线路电容
        netrc_max (float): 最大 RC 值约束
        buf_delay (float): 单个缓冲器的延迟

    返回:
        int: 最优的缓冲器数量 N
    """

    # 计算最大距离和其他约束参数
    Die_MD_max = die_w + die_h  # 版图内的最大曼哈顿距离
    k = 0.69 * 0.5 * r * c  # 常数因子
    D_max = np.sqrt((2 * max_rc) / (r * c))  # 约束条件下的最大允许距离

    # 检查输入距离是否在合法范围内
    if d < 0 or d > Die_MD_max:
        raise ValueError(f"距离 {d} 不在合法范围内 (0, {Die_MD_max})")

    # if d > math.sqrt(2*buf_delay/k):
    #
    #     N = d * math.sqrt(k / buf_delay) - 1
    #
    #     if N % 1 == 0:
    #         optimal_N = N
    #     else:
    #         N1 = int(d*math.sqrt(k/buf_delay)-1)
    #         L1 = k*math.pow(d, 2)/(N1+1)+N1*buf_delay
    #         N2 = int(d*math.sqrt(k/buf_delay)-1)+1
    #         L2 = k * math.pow(d, 2) / (N2 + 1) + N2 * buf_delay
    #         choose = sorted([[N1, L1], [N2, L2]], key=lambda x: x[1])
    #         optimal_N = choose[0][0]
    # else:
    #     # if d > 0.9*math.sqrt(2*buf_delay/k):
    #     #     optimal_N = 1
    #     # else:
    #     #     optimal_N = 0
    #     optimal_N = 0



    # 定义 N 的范围
    N_values = np.arange(10)  # N 从 0 到 30

    # 初始化最小延迟和对应的最优 N
    min_latency = np.inf  # 初始化为无穷大
    optimal_N = 0  # 初始化为无效值

    # 遍历所有 N，计算延迟，寻找最优 N
    for N in N_values:
        D_i = d / (N + 1)  # 每段距离 D_i
        if D_i <= D_max:
            # 计算当前配置下的总延迟
            latency = N * buf_delay + (N + 1) * k * math.pow(D_i, 2)
            # 更新最小延迟和最优 N
            if latency < min_latency:
                min_latency = latency
                optimal_N = N


    # 如果找不到合法的 N，则抛出错误
    if optimal_N == -1:
        raise ValueError(f"无法为给定距离 {d} 找到合法的缓冲器数量")

    return optimal_N



def delay_skew_analysis(F, die_w=die_width, die_h=die_height):
    """
    实现两部分功能：
    1. 画出FF的最长最短delay的路径
    2. 画出每一层级delay的stem图，分析差异
    3. 画出所有节点的延迟的散点图
    :param F: 输入的树
    :param max_delay_global:
    :param min_delay_global:
    :param avg_delay_global:
    :param die_w: 晶圆宽度
    :param die_h: 晶圆高度
    :return:
    """

    def get_path_to_root(F, node_name):
        """递归获取从指定节点到根节点的路径"""
        path = [node_name]
        parent_node = F.parents.get(node_name, None)
        while parent_node and parent_node != 'CLK':
            path.append(parent_node)
            parent_node = F.parents.get(parent_node, None)
        path.append('CLK')  # 假设根节点名称为 'CLK'
        path.reverse()  # 反转路径，使其从根节点到当前节点
        return path

    # 判断节点是否是FF，找到所有以FF开头的节点
    ff_nodes = [node for node in F.nodes if F.nodes[node].name.startswith('FF')]
    if not ff_nodes:
        print("没有找到任何FF节点。")
        return

    # 获取每个FF节点的延迟
    net_delays = [(node, F.nodes[node].delay) for node in ff_nodes if F.nodes[node].delay is not None]

    if len(net_delays) < 5:
        print("FF节点少于5个，无法进行延迟路径分析。")
        return

    # 获取延迟最大的5个FF节点和延迟最小的5个FF节点
    sorted_delays = sorted(net_delays, key=lambda x: x[1])
    min_delay_nodes = sorted_delays[:5]  # 延迟最小的5个FF节点
    max_delay_nodes = sorted_delays[-5:]  # 延迟最大的5个FF节点

    min_delay_node = sorted_delays[:1]  # 延迟最小的5个FF节点
    max_delay_node = sorted_delays[-1:]  # 延迟最大的5个FF节点

    min_ff_parent = F.parents[min_delay_node[0][0]]
    max_ff_parent = F.parents[max_delay_node[0][0]]

    min_buf_parent = F.parents[min_ff_parent]
    max_buf_parent = F.parents[max_ff_parent]

    avg_latency1 = 0.69*0.5*unit_r*unit_c*(math.pow(F.MD_Dis(F.nodes[min_buf_parent].position, F.nodes[min_ff_parent].position), 2) + F.get_avg_dis_of_children(min_buf_parent)) + buf_delay
    avg_latency2 = 0.69 * 0.5 * unit_r * unit_c * (math.pow(F.MD_Dis(F.nodes[max_buf_parent].position, F.nodes[max_ff_parent].position),2) + F.get_avg_dis_of_children(max_buf_parent)) + buf_delay
    print(f"最小延时的ff所在聚类到网格中心平均延时{avg_latency1} ns")
    print(f"最大延时的ff所在聚类到网格中心平均延时{avg_latency2} ns")
    print(f"目标延时为{0.69 * 0.5 * unit_r * unit_c * 1/8*math.pow(1/8*die_w + 1/16*die_h, 2) + buf_delay} ns")

    # 绘制最大延迟和最小延迟的路径
    plt.figure(figsize=(10, 8))
    for nodes_set, color, label in [(min_delay_nodes, 'blue', '最小延迟节点'),
                                    (max_delay_nodes, 'red', '最大延迟节点')]:
        for node, delay in nodes_set:
            path = get_path_to_root(F, node)  # 获取路径
            x_coords, y_coords = [], []
            for step in path:
                x, y = F.nodes[step].position
                x_coords.append(x)
                y_coords.append(y)
                # 标记路径中的每个节点
                plt.text(x, y, f'{step}\n{F.nodes[step].delay:.2f}', fontsize=14, color=color)

            # 使用线连接路径中的节点
            plt.plot(x_coords, y_coords, marker='o', linestyle='-', color=color, label=f'{label} - {node}')

    plt.title("最大延迟与最小延迟 FF 节点路径图")
    plt.xlabel("X 位置")
    plt.ylabel("Y 位置")
    plt.xlim(0, die_w)
    plt.ylim(0, die_h)
    # plt.legend()
    plt.grid(False)

    # 生成等间距的网格线位置
    num_grid_lines = 8  # 你希望的网格线数量

    # 使用 linspace 生成网格线位置（包括起点和终点）
    y_positions = np.linspace(0, die_h, 2*num_grid_lines + 1)
    x_positions = np.linspace(0, die_w, num_grid_lines + 1)

    # 添加自定义水平网格线
    for y_pos in y_positions:
        plt.axhline(y=y_pos, color='k', linestyle='--', linewidth=1)

    # 添加自定义垂直网格线
    for x_pos in x_positions:
        plt.axvline(x=x_pos, color='k', linestyle='--', linewidth=1)

    plt.show()


    # 获取深度的偏移
    depth_list = []

    # 获取所有节点的深度
    for node in F.nodes:
        F.nodes[node].depth = F.get_depth(node)  # 假设此函数正确设置了 depth 属性
        depth_list.append(F.nodes[node].depth)

    max_depth = max(depth_list)
    print(f'最大深度: {max_depth}')
    for depth in range(max_depth+1):
        depth_nodes = [
            node for node in F.nodes
            if F.nodes[node].depth == depth
        ]
        print(f'当前深度{depth}')
        if not depth_nodes:
            print(f"深度 {depth} 没有符合条件的节点。")
            continue

        net_delays = []
        x_coords, y_coords = [], []
        invalid_nodes = []

        for node in depth_nodes:
            position = F.nodes[node].position
            net_delay = F.nodes[node].delay

            if isinstance(position, (list, tuple, np.ndarray)) and len(position) == 2:
                x, y = position
                x_coords.append(x)
                y_coords.append(y)
            else:
                invalid_nodes.append(node)

            if net_delay is not None:
                net_delays.append((node, net_delay))
            else:
                invalid_nodes.append(node)

        delays = [delay for _, delay in net_delays]
        avg_delay_local = sum(delays) / len(delays)
        skew_local = max(delays) - min(delays)
        print(f"深度{depth}的skew: {skew_local}")

        # 绘制net_delay分布
        # if net_delays:
        #     names, delays = zip(*net_delays)
        #     plt.figure(figsize=(12, 6))
        #     plt.stem(names, delays, basefmt=" ", use_line_collection=True)
        #     plt.axhline(y=avg_delay_local, color='b', linestyle='-', label=f'平均延迟: {avg_delay_local:.2f}')
        #     plt.axhline(y=avg_delay_global, color='r', linestyle='-', label=f'全局平均延迟: {avg_delay_global:.2f}')
        #     plt.axhline(y=max_delay_global, color='g', linestyle='-', label=f'全局最大延迟: {max_delay_global:.2f}')
        #     plt.axhline(y=min_delay_global, color='y', linestyle='-', label=f'全局最小延迟: {min_delay_global:.2f}')
        #     plt.xticks([])
        #     plt.xlabel("节点名称")
        #     plt.ylabel("net_delay")
        #     plt.title(f"深度 {depth} 层级的 net_delay 分布")
        #     plt.grid(True)
        #     plt.savefig("case2_data/" + "depth" + str(depth) + ".png")
        #     plt.show()  # 避免阻塞

    # ------------------- 新增功能：绘制所有节点的延迟散点图 -------------------

    # 获取所有节点的延迟和位置
    all_nodes = [node for node in F.nodes if F.nodes[node].name.startswith('BUF') and F.nodes[node].delay is not None and F.nodes[node].position is not None]
    if not all_nodes:
        print("没有找到任何具有延迟和位置的节点。")
        return

    x_all = [F.nodes[node].position[0] for node in all_nodes]
    y_all = [F.nodes[node].position[1] for node in all_nodes]
    delays_all = [F.nodes[node].delay for node in all_nodes]

    plt.figure(figsize=(10, 8))
    scatter = plt.scatter(x_all, y_all, c=delays_all, cmap='plasma', alpha=0.7)
    plt.colorbar(scatter, label='延迟 (ns)')
    plt.title("所有节点的延迟散点图")
    plt.xlabel("X 位置")
    plt.ylabel("Y 位置")
    plt.xlim(0, die_w)
    plt.ylim(0, die_h)
    plt.grid(False)

    # 生成等间距的网格线位置
    num_grid_lines = 8  # 你希望的网格线数量

    # 使用 linspace 生成网格线位置（包括起点和终点）
    y_positions = np.linspace(0, die_h, num_grid_lines + 1)
    x_positions = np.linspace(0, die_w, num_grid_lines + 1)

    # 添加自定义水平网格线
    for y_pos in y_positions:
        plt.axhline(y=y_pos, color='k', linestyle='--', linewidth=1)

    # 添加自定义垂直网格线
    for x_pos in x_positions:
        plt.axvline(x=x_pos, color='k', linestyle='--', linewidth=1)

    plt.show()


def save_clusters(clusters, clusters_center, clusters_path='clusters.pkl', centers_path='clusters_center.pkl'):
    """
    将聚类结果保存到指定的文件路径中。

    参数:
    - clusters: 聚类结果
    - clusters_center: 聚类中心
    - clusters_path: 保存聚类结果的文件路径（默认为 'clusters.pkl'）
    - centers_path: 保存聚类中心的文件路径（默认为 'clusters_center.pkl'）
    """

    with open(clusters_path, 'wb') as file:
        pickle.dump(clusters, file)
    with open(centers_path, 'wb') as file:
        pickle.dump(clusters_center, file)


def load_clusters(clusters_path='clusters.pkl', centers_path='clusters_center.pkl'):
    """
    从指定的文件路径中加载聚类结果和聚类中心。

    参数:
    - clusters_path: 聚类结果文件的路径（默认为 'clusters.pkl'）
    - centers_path: 聚类中心文件的路径（默认为 'clusters_center.pkl'）

    返回:
    - clusters: 加载的聚类结果
    - clusters_center: 加载的聚类中心
    """
    if not os.path.exists(clusters_path):
        raise FileNotFoundError(f"聚类结果文件未找到: {clusters_path}")
    if not os.path.exists(centers_path):
        raise FileNotFoundError(f"聚类中心文件未找到: {centers_path}")

    with open(clusters_path, 'rb') as file:
        clusters = pickle.load(file)

    with open(centers_path, 'rb') as file:
        clusters_center = pickle.load(file)

    return clusters, clusters_center

def cluster_analysis(clusters, method):
    cluster_sizes = [len(cluster) for cluster in clusters]
    cluster_sizes_sorted = sorted(cluster_sizes,reverse=True)

    # 2. 每100个聚类取一次样本
    sample_interval = 10
    sampled_sizes = cluster_sizes_sorted[::sample_interval]

    # 3. 输出stem图
    plt.figure(figsize=(10, 6))
    plt.stem(range(len(sampled_sizes)), sampled_sizes, basefmt=" ", use_line_collection=True)
    plt.title("Cluster Sizes (Sampled Every 100 Clusters)")
    plt.xlabel("Sampled Cluster Index")
    plt.ylabel("Sampled Cluster Size")
    plt.grid(True)
    plt.show()

    # 4. 创建并保存Excel表格
    # 将采样后的聚类大小和索引作为数据
    sampled_data = {'Sampled Cluster Index': range(len(sampled_sizes)), 'Sampled Cluster Size': sampled_sizes}
    df_sampled = pd.DataFrame(sampled_data)

    # 保存Excel文件
    excel_file = 'sampled_cluster_sizes_' + method + '.xlsx'
    df_sampled.to_excel(excel_file, index=False)

    # 输出确认信息
    print(f"最底层聚类数量: {len(clusters)}")
    print(f"已生成采样后的聚类大小的stem图和Excel文件：{excel_file}")