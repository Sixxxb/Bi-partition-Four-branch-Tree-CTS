import os
os.environ["OMP_NUM_THREADS"] = "8"
os.environ["OPENBLAS_NUM_THREADS"] = "8"
os.environ["MKL_NUM_THREADS"] = "8"
os.environ["VECLIB_MAXIMUM_THREADS"] = "8"
os.environ["NUMEXPR_NUM_THREADS"] = "8"

import sys
import numpy as np
import matplotlib.pyplot as plt
from read_problem_def import *
from read_constants import *
import math
from math import sqrt
from collections import defaultdict, deque
# from multiprocessing import Pool
import time
# import random
# import re
import pickle
from scipy.spatial import KDTree

from functools import wraps

from sklearn.cluster import MiniBatchKMeans


from shapely.geometry import box, Polygon, MultiPolygon
from shapely.ops import unary_union



# 设置递归深度限制
sys.setrecursionlimit(3000)

# 设置文件夹路径
folder_path = '服务器文件4/服务器文件4/case1'
# folder_path = '服务器文件2/服务器文件2/example_problem'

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

        # 获取该节点的所有子节点并更新它们的 delay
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


    # 计算曼哈顿距离
    def MD_Dis(self, pos1, pos2):
        """计算曼哈顿距离"""
        return abs(pos1[0] - pos2[0]) + abs(pos1[1] - pos2[1])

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

    # 获取某个节点的 net_rc（净 RC 值）
    def get_net_rc(self, node_name):
        if node_name in self.nodes:
            return self.nodes[node_name].net_rc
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

    # 绘制树结构
    def draw_tree(self):
        pos = self.get_positions()
        plt.figure(figsize=(8, 6))
        for u in self.nodes:
            for v in self.nodes[u].children:
                x1, y1 = pos[u]
                x2, y2 = pos[v]
                plt.plot([x1, x2], [y1, y2], 'k-', linewidth=0.5)
        for name, (x, y) in pos.items():
            plt.scatter(x, y, s=100, color='blue')
            plt.text(x, y, name, fontsize=12, ha='right', va='bottom')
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
    plt.scatter(x_coords, y_coords, s=10, c='red', label='BUF 节点', zorder=3)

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
    plt.legend()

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
    plt.scatter(x_coords, y_coords, s=10, c='red', label='BUF 节点', zorder=3)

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
            plt.plot([buf_x, connected_x], [buf_y, connected_y], 'g--', linewidth=1)

    # 打印 BUF 节点之间的连接关系
    print(f"BUF 节点之间的连接关系：")
    for buf_name, connected_bufs in buf_connections.items():
        if connected_bufs:
            print(f" - {buf_name} 连接到: {', '.join(connected_bufs)}")
        else:
            print(f" - {buf_name} 没有连接到其他 BUF 节点。")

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
    plt.legend()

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
            fanout = F.get_fanout(node_name)
            net_rc = F.get_net_rc(node_name)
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
                plt.text(x, y, f'{step}\n{F.nodes[step].delay:.2f}', fontsize=8, color=color)

            # 使用线连接路径中的节点
            plt.plot(x_coords, y_coords, marker='o', linestyle='-', color=color, label=f'{label} - {node}')

    plt.title("最大延迟与最小延迟 FF 节点路径图")
    plt.xlabel("X 位置")
    plt.ylabel("Y 位置")
    plt.xlim(0, die_w)
    plt.ylim(0, die_h)
    plt.legend()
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
    # 确保保存路径的目录存在
    os.makedirs(os.path.dirname(clusters_path), exist_ok=True)
    os.makedirs(os.path.dirname(centers_path), exist_ok=True)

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






# 检查overlap并对违规buf给出可选择点
def check_near_overlap(F, node_name, ff_kdtree, ff_positions, other_buf_nodes, diearea, FF_SIZE, BUF_SIZE):

    original_position = F.nodes[node_name].position
    print(f"BUF节点 {node_name} 的原始位置: {original_position}")

    other_buf_positions = [(int(F.nodes[node_name].position[0]), int(F.nodes[node_name].position[1])) for node_name in other_buf_nodes]

    if other_buf_positions:
        other_buf_kdtree = KDTree(other_buf_positions)
    else:
        other_buf_kdtree = None  # 如果没有BUF节点，跳过重叠检查

    # 阈值半径r
    radius_lim = sqrt((BUF_SIZE[0]+FF_SIZE[0])**2+(BUF_SIZE[1]+FF_SIZE[1])**2)/2 + 1
    # 初始半径
    radius0 = 2*radius_lim
    def cal_space(F, node_name, ff_kdtree, ff_positions, other_buf_kdtree, diearea, FF_SIZE, BUF_SIZE, radius):

        print(f"{node_name}的搜索半径为{radius}")

        dr = radius - radius_lim
        dx = dr*(BUF_SIZE[0]+FF_SIZE[0])/2/radius_lim
        dy = dr*(BUF_SIZE[1]+FF_SIZE[1])/2/radius_lim

        # 以radius计算r查询kd树
        indices_ff = ff_kdtree.query_ball_point([original_position[0], original_position[1]], r=radius)
        indices_other_buf = other_buf_kdtree.query_ball_point([original_position[0], original_position[1]], r=radius)

        ffs = []
        other_bufs = []

        cluster_xmin = max(original_position[0] - BUF_SIZE[0]/2 - dx, diearea[0][0])
        cluster_ymin = max(original_position[1] - BUF_SIZE[0]/2 - dy, diearea[0][1])
        cluster_xmax = min(original_position[0] + BUF_SIZE[1]/2 + dx, diearea[2][0])
        cluster_ymax = min(original_position[1] + BUF_SIZE[1]/2 + dy, diearea[2][1])

        cluster = box(cluster_xmin, cluster_ymin, cluster_xmax, cluster_ymax)

        for idx in indices_ff:
            ff_x, ff_y = ff_positions[idx]
            ffs.append((ff_x - FF_SIZE[0] / 2, ff_y - FF_SIZE[1] / 2, ff_x + FF_SIZE[0] / 2, ff_y + FF_SIZE[1] / 2))

        for idx in indices_other_buf:
            buf_x, buf_y = other_buf_positions[idx]
            other_bufs.append(
                (buf_x - BUF_SIZE[0] / 2, buf_y - BUF_SIZE[1] / 2, buf_x + BUF_SIZE[0] / 2, buf_y + BUF_SIZE[1] / 2))

        # 创建FF的多边形
        ff_polygons = [box(minx, miny, maxx, maxy) for (minx, miny, maxx, maxy) in ffs]
        # 创建其他buf的多边形
        other_buf_polygons = [box(minx, miny, maxx, maxy) for (minx, miny, maxx, maxy) in other_bufs]
        # 创建当前buf的多边形
        current_buf_polygon = box(original_position[0] - BUF_SIZE[0] / 2,
                                  original_position[1] - BUF_SIZE[1] / 2,
                                  original_position[0] + BUF_SIZE[0] / 2,
                                  original_position[1] + BUF_SIZE[1] / 2)

        # 计算所有FF和其他BUF单元的联合区域
        combined_polygons = ff_polygons + other_buf_polygons
        combined_union = unary_union(combined_polygons)

        # 计算交集
        intersection = current_buf_polygon.intersection(combined_union)

        # 计算空区域
        free_space = cluster.difference(combined_union)

        return intersection, free_space

    intersection, free_space = cal_space(F, node_name, ff_kdtree, ff_positions, other_buf_kdtree, diearea, FF_SIZE, BUF_SIZE, radius0)

    violation = 0

    if not intersection.is_empty:
        violation = 1
        print(f"{node_name}与邻近存在重叠！")
        print(f"重叠区域的面积: {intersection.area}")


        def find_optional_buf_position(node_name, free_space, step_size_net, step_size_45):

            # 寻找可插入BUF的位置
            insert_position = (-1, -1)

            # 定义BUF的尺寸
            buf_width = BUF_SIZE[0]
            buf_height = BUF_SIZE[1]

            def find_insert_position_bfs(node_name ,free_space, original_position, buf_width, buf_height, step_size_net):
                split_polygons = split_free_space(free_space, buf_width, buf_height, step_size_net)

                candidates = get_candidate_positions(split_polygons, buf_width, buf_height, step_size_net)

                valid_positions = validate_candidates(candidates, free_space, buf_width, buf_height)

                insert_position = select_best_position(F, node_name, valid_positions, original_position[0], original_position[1])

                return insert_position

            # 对于多个扇出的buf
            if len(F.nodes[node_name].children) >= 2:

                insert_position = find_insert_position_bfs(node_name, free_space, original_position, buf_width, buf_height, step_size_net)
                radius = 2*radius_lim

                while insert_position is None:
                    radius += radius_lim
                    _, new_free_space = cal_space(F, node_name, ff_kdtree, ff_positions, other_buf_kdtree, diearea, FF_SIZE, BUF_SIZE, radius)
                    insert_position = find_insert_position_bfs(node_name, new_free_space, original_position, buf_width, buf_height, step_size_net)

                if insert_position:
                    print(f"为多扇出的{node_name}找到可插入点{insert_position}")
                else:
                    insert_position = (-1, -1)

            # 对于一对一buf
            else:

                parent_node_name = F.parents[node_name]

                # 读取第一个子节点的键
                child_node_name = next(iter(F.nodes[node_name].children.keys()))

                parent_node_position = F.nodes[parent_node_name].position
                child_node_position = F.nodes[child_node_name].position

                def cal_bound_points(node_position, pointA, pointB):
                    """
                    方程形式 y=kx+b
                    :param node_position: 当前需要调整的节点
                    :param pointA: 父节点
                    :param pointB: 子节点
                    :return: up_position上边界坐标, down_position下边界坐标, k表示down到up的归一化方向
                    """

                    vector, length = calculate_unit_direction_vector(pointA, pointB)

                    k = -(vector[1] * vector[0]) / abs((vector[1] * vector[0]))
                    b = node_position[1] - k * node_position[0]

                    y_min = min(pointA[1], pointB[1])
                    y_max = max(pointA[1], pointB[1])

                    up_position = [int((y_max - b) / k), int(y_max)]
                    down_position = [int((y_min - b) / k), int(y_min)]

                    return up_position, down_position, k, b

                up_position, down_position, k, b = cal_bound_points(original_position, parent_node_position, child_node_position)

                new_pos = down_position
                for i in range(int(down_position[0]), int(up_position[0]) + 1, step_size_45):
                    new_pos[0] = i
                    new_pos[1] = k * new_pos[0] + b
                    current_buf_polygon = box(new_pos[0] - BUF_SIZE[0] / 2, new_pos[1] - BUF_SIZE[1] / 2, new_pos[0] + BUF_SIZE[0] / 2, new_pos[1] + BUF_SIZE[0] / 2)

                    if free_space.contains(current_buf_polygon):
                        insert_position = (new_pos[0], new_pos[1])
                        break
                    else:
                        _, new_free_space = cal_space(F, node_name, ff_kdtree, ff_positions, other_buf_kdtree, diearea, FF_SIZE, BUF_SIZE, radius=10000)
                        if new_free_space.contains(current_buf_polygon):
                            insert_position = (new_pos[0], new_pos[1])
                        else:
                            continue

                if insert_position == (-1, -1):
                    print(f"一对一buf{node_name}未在45度线上找到合适点，将在范围内进行网格遍历")
                    insert_position = find_insert_position_bfs(node_name, free_space, original_position, buf_width, buf_height, step_size_net)

                    radius = 2*radius_lim

                    while insert_position is None:
                        radius += radius_lim
                        _, new_free_space = cal_space(F, node_name, ff_kdtree, ff_positions, other_buf_kdtree, diearea, FF_SIZE, BUF_SIZE, radius)

                        insert_position = find_insert_position_bfs(node_name, new_free_space, original_position, buf_width, buf_height, step_size_net)


                    if insert_position:
                        print(f"为一对一{node_name}进行网格遍历找到可插入点{insert_position}")
                    else:
                        insert_position = (-1, -1)

                else:
                    print(f"为一对一buf{node_name}在45度线上找到可插入点{(new_pos[0], new_pos[1])}")

            return insert_position

        # check出问题后提供可选择点
        insert_position = find_optional_buf_position(node_name, free_space, 980, 100)

    else:
        violation = 0
        insert_position = (-1, -1)
        print(f"{node_name}不重叠")

    return violation, insert_position






def split_free_space(free_space, buf_width, buf_height, step_size_net):
    """
    对空闲区域进行分割，确保每个子区域至少可以容纳一个BUF。

    参数:
    - free_space: Shapely的几何对象（Polygon或MultiPolygon）
    - buf_width, buf_height: BUF的宽度和高度
    - step_size_net: 网格步长

    返回:
    - split_polygons: 分割后的子区域列表
    """
    # 计算BUF所需的最小区域（考虑步长）
    min_area = buf_width * buf_height

    # 使用buffer对free_space进行膨胀，以确保分割时不会遗漏边缘
    buffered_free_space = free_space.buffer(step_size_net/2, join_style=2)  # JOIN_STYLE_FLAT

    # 使用minimum_rotated_rectangle获取最小旋转矩形，辅助分割
    min_rect = buffered_free_space.minimum_rotated_rectangle

    # 生成一个覆盖整个空闲区域的网格
    minx, miny, maxx, maxy = buffered_free_space.bounds
    grid_polygons = []
    for x in range(int(minx), int(maxx) + step_size_net, step_size_net):
        for y in range(int(miny), int(maxy) + step_size_net, step_size_net):
            grid = box(x, y, x + step_size_net, y + step_size_net)
            if buffered_free_space.intersects(grid):
                intersection = buffered_free_space.intersection(grid)
                if intersection.area >= min_area:
                    grid_polygons.append(intersection)
                    # print(intersection)

    # print(f"空闲网格长度：{len(grid_polygons)}")
    # 合并所有符合条件的子区域
    # split_polygons = unary_union(grid_polygons)

    # 确保返回的是一个列表
    # if isinstance(split_polygons, Polygon):
    #     split_polygons = [split_polygons]
    # elif isinstance(split_polygons, MultiPolygon):
    #     split_polygons = list(split_polygons.geoms)

    return grid_polygons


def get_candidate_positions(split_polygons, buf_width, buf_height, step_size_net):
    """
    从分割后的子区域提取候选BUF插入位置。

    参数:
    - split_polygons: 分割后的子区域列表
    - buf_width, buf_height: BUF的宽度和高度
    - step_size_net: 网格步长

    返回:
    - candidates: 候选位置列表 [(x1, y1), (x2, y2), ...]
    """
    candidates = []
    for poly in split_polygons:
        centroid = poly.centroid
        x, y = centroid.x, centroid.y

        # 对齐到网格
        x_grid = (int(x) // step_size_net) * step_size_net + buf_width/2
        y_grid = (int(y) // step_size_net) * step_size_net + buf_height/2

        candidates.append((x_grid, y_grid))

    return candidates


def validate_candidates(candidates, free_space, buf_width, buf_height):
    """
    验证候选位置是否适合插入BUF。

    参数:
    - candidates: 候选位置列表 [(x1, y1), (x2, y2), ...]
    - free_space: Shapely的几何对象，表示可用空间
    - buf_width, buf_height: BUF的宽度和高度

    返回:
    - valid_positions: 有效的插入位置列表 [(x1, y1), (x2, y2), ...]
    """
    valid_positions = []
    for (x, y) in candidates:
        candidate_buf = box(x - buf_width / 2, y - buf_height / 2, x + buf_width / 2, y + buf_height / 2)
        if free_space.contains(candidate_buf):
            valid_positions.append((x, y))

    return valid_positions


def select_best_position(F, node_name, valid_positions, center_x, center_y):
    """
    从有效的插入位置中选择合适的位置。

    参数:
    - valid_positions: 有效的插入位置列表 [(x1, y1), (x2, y2), ...]
    - center_x, center_y: 中心点坐标

    返回:
    - best_position: 最优插入位置 (x, y) 或 None
    """
    if not valid_positions:
        return None

    # # 计算每个位置到中心的距离
    # distances = [sqrt((x - center_x) ** 2 + (y - center_y) ** 2) for (x, y) in valid_positions]
    #
    # # 找到最小距离的位置
    # min_index = distances.index(min(distances))
    # best_position = valid_positions[min_index]

    skew = []
    print(f"当前BUF可选点个数为{len(valid_positions)}")

    for pos in valid_positions:
        F.nodes[node_name].position = pos
        latency = [F.nodes[child_name].delay for child_name in F.nodes[node_name].children.keys()]
        min_index = latency.index(min(latency))
        max_index = latency.index(max(latency))
        print(f"当前选定的pos下，子节点skew为{latency[max_index] - latency[min_index]}")
        skew.append(latency[max_index] - latency[min_index])

    min_i = skew.index(min(skew))
    best_position = valid_positions[min_i]

    return best_position





def kmeans_clustering(F, nodes, max_fanout, max_rc):
    """
    对当前层的节点进行聚类，确保每个聚类的大小不超过 max_fanout，
    并且每个聚类的 net_rc <= max_rc。同时，尽量保证聚类内的 FF 数量接近 max_fanout，
    并最小化缓冲器中心点到 FF 的曼哈顿距离的方差。

    参数：
    - F: ClockTree 对象。
    - nodes: 当前层的节点列表。
    - max_fanout: 最大扇出数。
    - max_rc: 最大 RC 值。

    返回：
    - clusters: 聚类后的节点列表。
    - centers: 聚类中心坐标列表。
    """
    from collections import deque

    if not nodes:
        return [], []

    node_positions = np.array([F.nodes[name].position for name in nodes])

    # 计算需要的初始聚类数量，确保每个聚类不超过 max_fanout
    initial_num_clusters = max(1, math.ceil(len(nodes) / max_fanout))
    print(f"初始聚类数量: {initial_num_clusters}")

    # 使用 MiniBatchKMeans 进行初步聚类
    kmeans = MiniBatchKMeans(n_clusters=initial_num_clusters, batch_size=1000, random_state=42, verbose=0)
    kmeans.fit(node_positions)

    initial_clusters = [[] for _ in range(initial_num_clusters)]
    for idx, label in enumerate(kmeans.labels_):
        initial_clusters[label].append(nodes[idx])

    initial_centers = kmeans.cluster_centers_

    adjusted_clusters = []
    adjusted_centers = []

    # 队列用于存储需要处理的聚类
    clusters_to_process = deque(zip(initial_clusters, initial_centers))

    while clusters_to_process:
        current_cluster, current_center = clusters_to_process.popleft()
        cluster_size = len(current_cluster)

        # print('当前聚类为：',current_cluster)

        # 计算当前聚类的 net_rc
        net_rc = 0.0
        for node in current_cluster:
            distance = F.MD_Dis(current_center, F.nodes[node].position)
            net_rc += F.unit_r * F.unit_c * (distance ** 2) / 2

        # 检查聚类是否满足大小和 net_rc 约束
        if cluster_size <= max_fanout and net_rc <= max_rc:
            adjusted_clusters.append(current_cluster)
            adjusted_centers.append(current_center)
            # print(f"接受聚类: 大小={cluster_size}, net_rc={net_rc:.12f}")
        else:
            # 如果聚类大小超过 max_fanout 或 net_rc 超过 max_rc，需要进一步拆分
            if cluster_size <= 1:
                # 单个节点仍然超过 net_rc，发出警告并接受该聚类
                print(f"警告: 单个节点的 net_rc 超过 max_rc。节点: {current_cluster}, net_rc: {net_rc:.12f}")
                adjusted_clusters.append(current_cluster)
                adjusted_centers.append(current_center)
                continue

            # 确定需要拆分的子聚类数量
            # 拆分数量基于大小和 net_rc，确保拆分后每个子聚类都可能满足约束
            split_by_fanout = math.ceil(cluster_size / max_fanout)
            split_by_rc = math.ceil(net_rc / max_rc) if max_rc > 0 else 1
            sub_num = max(split_by_fanout, split_by_rc)

            # print(f"拆分聚类: 大小={cluster_size}, net_rc={net_rc:.12f} 拆分为 {sub_num} 个子聚类")

            # 使用 MiniBatchKMeans 进一步拆分当前聚类
            sub_positions = np.array([F.nodes[name].position for name in current_cluster])
            sub_kmeans = MiniBatchKMeans(n_clusters=sub_num, batch_size=1000, random_state=42, verbose=0)
            sub_kmeans.fit(sub_positions)
            sub_labels = sub_kmeans.labels_
            sub_centers = sub_kmeans.cluster_centers_

            sub_clusters = [[] for _ in range(sub_num)]
            for idx, label in enumerate(sub_labels):
                sub_clusters[label].append(current_cluster[idx])

            for sub_cluster, sub_center in zip(sub_clusters, sub_centers):
                if len(sub_cluster) == 0:
                    continue
                clusters_to_process.append((sub_cluster, sub_center))

    return adjusted_clusters, adjusted_centers


def Insert_BUF_of_Cluster_FF(F, clusters, centers):
    buf_index = 1
    buffer_nodes = []

    for cluster, center_pos in zip(clusters, centers):
        # buf_pos = np.round(center_pos).astype(int)
        buf_pos = center_pos
        buf_name = f'BUF{buf_index}'
        F.add_node(buf_name, buf_pos)
        buf_index += 1

        for node in cluster:
            F.add_edge(buf_name, node)

        buffer_nodes.append(buf_name)

    return buffer_nodes

# 聚类中心插入buf
def Insert_BUF_of_Cluster_BUF(F, clusters, centers):
    # 获取现有BUF节点的最大索引
    buf_index = max([int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()] + [0]) + 1
    buffer_nodes = []

    for cluster, center_pos in zip(clusters, centers):
        # 直接选取聚类中心的整数坐标作为BUF位置
        # buf_pos = np.round(center_pos).astype(int)
        # 使用浮点数坐标
        buf_pos = center_pos

        buf_name = f'BUF{buf_index}'
        buf_index += 1
        F.add_node(buf_name, buf_pos)

        if len(cluster) == 1:
            existing_node = cluster[0]
            existing_pos = F.nodes[existing_node].position
            if existing_pos is not None and np.array_equal(existing_pos, buf_pos):
                print(f"当前中心插入的{buf_name}与已有的{existing_node}重合, 以已有的BUF为当前BUF")
                F.remove_node(buf_name)
                buf_index -= 1
                buffer_nodes.append(existing_node)
            else:
                # 如果位置不重合，仍然连接BUF和节点
                F.add_edge(buf_name, existing_node)
                buffer_nodes.append(buf_name)
        else:
            for node in cluster:
                F.add_edge(buf_name, node)
                print(f"子节点{node}坐标",F.nodes[node].position)
                print(f"父节点{buf_name}坐标",F.nodes[buf_name].position)
            buffer_nodes.append(buf_name)

    return buffer_nodes



def initial_buffer_insertion(F, leaf_nodes, CLK_pos, diearea, grid_levels=[16, 4, 1]):
    """
    通过多层次迭代的方式插入缓冲器，并将其连接到时钟源。

    参数：
    - F: 时钟树图对象 (networkx.Graph)
    - leaf_nodes: 叶节点列表
    - CLK_pos: 时钟源的坐标 (x, y)
    - diearea: 版图区域的四个顶角坐标 [(x_min, y_min), ..., (x_max, y_max)]
    - grid_levels: 网格划分级别列表（如 [16, 4, 1]）
    """

    (x_min, y_min) = diearea[0]
    (x_max, y_max) = diearea[2]

    # 初始化缓冲器索引，确保BUF名称唯一
    buf_index = max([int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()] + [0]) + 1

    def calculate_grid_size(n, width, height):
        """计算网格尺寸"""
        grid_width = width / math.sqrt(n)
        grid_height = height / math.sqrt(n)
        return grid_width, grid_height

    def assign_nodes_to_grid(nodes, grid_width, grid_height, x_offset=0, y_offset=0):
        """将节点分配到对应的网格中"""
        grid = {}
        for node in nodes:
            x, y = F.nodes[node].position
            grid_x = int((x - x_offset) // grid_width)
            grid_y = int((y - y_offset) // grid_height)
            if (grid_x, grid_y) not in grid:
                grid[(grid_x, grid_y)] = []
            grid[(grid_x, grid_y)].append(node)
        return grid

    def calculate_center(grid_position, grid_width, grid_height, x_offset=0, y_offset=0):
        """计算网格中心位置"""
        center_x = (grid_position[0] + 0.5) * grid_width + x_offset
        center_y = (grid_position[1] + 0.5) * grid_height + y_offset
        return (center_x, center_y)

    def apply_non_linear_mapping(pos, unit_vector, c):
        """
        对缓冲器位置应用非线性映射。

        参数：
        - pos: 原始坐标 (x, y)
        - unit_vector: 单位方向向量 (u_x, u_y)
        - c: 常数，计算公式为 (u_x * y - u_y * x) / u_x

        返回:
        - trans_buf_pos: 映射后的坐标 (x', y')
        """
        x, y = pos
        denominator = (unit_vector[1] / unit_vector[0] + 1) if unit_vector[0] != 0 else 1
        if denominator == 0:
            return (x, y)
        new_x = (x + y - c) / denominator
        new_y = -(x + y - c) / denominator + x + y
        return (new_x, new_y)

    def buffer_insertion_for_group(group_nodes, x_offset, y_offset, area_width, area_height):
        """
        在给定的节点组中插入缓冲器

        返回:
        - optimize_buf_nodes: 当前组插入的缓冲器列表
        - updated_buf_index: 更新后的缓冲器索引
        """
        optimize_buf_nodes = []
        current_level_nodes = group_nodes.copy()

        existing_buf_indices = [
            int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()
        ]
        current_buf_index = max(existing_buf_indices, default=0) + 1

        for grid_size in grid_levels:
            grid_width, grid_height = calculate_grid_size(grid_size, area_width, area_height)
            node_grid = assign_nodes_to_grid(current_level_nodes, grid_width, grid_height, x_offset, y_offset)
            next_level_nodes = []

            for grid_position, group in node_grid.items():
                group_center = calculate_center(grid_position, grid_width, grid_height, x_offset, y_offset)

                if group ==None:
                    break

                buf_name = f'BUF{current_buf_index}'
                center_name = buf_name
                next_level_nodes.append(center_name)
                current_buf_index += 1
                F.add_node(buf_name, group_center)

                if grid_size == max(grid_levels):
                    # 连接缓冲器到叶节点
                    for node_name in group:
                        F.add_edge(center_name, node_name)
                else:
                    # 仅对第一象限进行缓冲器插入
                    # 选择相对于 group_center 在第一象限的代表节点
                    representative_node = None
                    for node in group:
                        x, y = F.nodes[node].position
                        if x > group_center[0]:
                            if y > group_center[1]:
                                representative_node = node
                                node_name_1 = node
                            else:
                                node_name_4 = node
                        else:
                            if y > group_center[1]:
                                node_name_2 = node
                            else:
                                node_name_3 = node


                    if representative_node:
                        unit_vector, length = calculate_unit_direction_vector(group_center, F.nodes[representative_node].position)
                        d = F.MD_Dis(group_center, F.nodes[representative_node].position)

                        N = Best_N_of_BUF(d, die_width, die_height, unit_r, unit_c, max_rc, buf_delay)
                        if N >= 1:
                            buf_positions_first_quadrant = []
                            for i in range(1, N + 1):
                                pos = (group_center[0] + unit_vector[0] * (length / (N + 1)) * i,
                                       group_center[1] + unit_vector[1] * (length / (N + 1)) * i)
                                buf_positions_first_quadrant.append(pos)

                            # 计算常数 c
                            if len(buf_positions_first_quadrant) >= 1 and unit_vector[0] != 0:
                                trans_buf_pos_1 = [0,0]
                                trans_buf_pos_1[0] = buf_positions_first_quadrant[0][0]+buf_positions_first_quadrant[0][1]-group_center[1]
                                trans_buf_pos_1[1] = group_center[1]
                                unit_vector, length = calculate_unit_direction_vector(trans_buf_pos_1, F.nodes[representative_node].position)
                                c = (unit_vector[0] * trans_buf_pos_1[1] - unit_vector[1] * trans_buf_pos_1[0]) / unit_vector[0]
                            else:
                                c = 0

                            buf_name = f'BUF{current_buf_index}'
                            buf_14_name = buf_name
                            current_buf_index += 1
                            F.add_node(buf_14_name, trans_buf_pos_1)
                            F.add_edge(center_name, buf_14_name)

                            buf_name = f'BUF{current_buf_index}'
                            buf_23_name = buf_name
                            current_buf_index += 1
                            F.add_node(buf_23_name, (2*group_center[0]-trans_buf_pos_1[0], trans_buf_pos_1[1]))
                            F.add_edge(center_name, buf_23_name)

                            transformed_positions = []
                            for pos in buf_positions_first_quadrant[1:]:
                                trans_buf_pos = apply_non_linear_mapping(pos, unit_vector, c)
                                transformed_positions.append(trans_buf_pos)

                            last_buf_name = buf_14_name

                            for pos in transformed_positions:
                                buf_name = f'BUF{current_buf_index}'
                                current_buf_index += 1
                                F.add_node(buf_name, pos)
                                F.add_edge(last_buf_name, buf_name)
                                last_buf_name = buf_name

                            F.add_edge(last_buf_name, node_name_1)

                            pos_mirror_x = []
                            pos_mirror_xy = []
                            pos_mirror_y = []

                            for pos in transformed_positions:
                                # 镜像到第二象限（相对于 y 轴）
                                pos_mirror_y.append((group_center[0] - (pos[0] - group_center[0]),
                                                pos[1]))

                            last_buf_name = buf_23_name

                            for pos in pos_mirror_y:
                                buf_name = f'BUF{current_buf_index}'
                                current_buf_index += 1
                                F.add_node(buf_name, pos)
                                F.add_edge(last_buf_name, buf_name)
                                last_buf_name = buf_name

                            F.add_edge(last_buf_name, node_name_2)

                            for pos in transformed_positions:
                                # 镜像到第四象限
                                pos_mirror_x.append((pos[0], group_center[1] - (pos[1] - group_center[1])))


                            last_buf_name = buf_14_name

                            for pos in pos_mirror_x:
                                buf_name = f'BUF{current_buf_index}'
                                current_buf_index += 1
                                F.add_node(buf_name, pos)
                                F.add_edge(last_buf_name, buf_name)
                                last_buf_name = buf_name

                            F.add_edge(last_buf_name, node_name_4)

                            for pos in transformed_positions:
                                # 镜像到第三象限
                                pos_mirror_xy.append((group_center[0] - (pos[0] - group_center[0]),
                                                 group_center[1] - (pos[1] - group_center[1])))

                            last_buf_name = buf_23_name

                            for pos in pos_mirror_xy:
                                buf_name = f'BUF{current_buf_index}'
                                current_buf_index += 1
                                F.add_node(buf_name, pos)
                                F.add_edge(last_buf_name, buf_name)
                                last_buf_name = buf_name

                            F.add_edge(last_buf_name, node_name_3)
                        else:
                            for node_name in group:
                                F.add_edge(center_name, node_name)

            # 更新下一层的缓冲器节点
            current_level_nodes = next_level_nodes

        optimize_buf_nodes = current_level_nodes

        return optimize_buf_nodes

    def divide_into_halves(F, leaf_nodes, CLK_pos):
        """
        根据 CLK_pos 的 y 坐标将叶节点分为上半区和下半区。

        参数：
        - F: 时钟树图对象 (networkx.Graph)
        - leaf_nodes: 叶节点列表
        - CLK_pos: 时钟源的坐标 (x, y)

        返回:
        - upper_half_nodes: 上半区的叶节点列表
        - lower_half_nodes: 下半区的叶节点列表
        """
        upper_half_nodes = []
        lower_half_nodes = []
        split_y = CLK_pos[1]  # 以CLK的y坐标进行分区

        for node in leaf_nodes:
            x, y = F.nodes[node].position
            if y <= split_y:
                lower_half_nodes.append(node)
            else:
                upper_half_nodes.append(node)

        return upper_half_nodes, lower_half_nodes

    optimize_buf_nodes = []

    # 处理上半区和下半区
    upper_half_nodes, lower_half_nodes = divide_into_halves(F, leaf_nodes, CLK_pos)

    if upper_half_nodes:
        upper_diearea = [(x_min, CLK_pos[1]), (x_max, CLK_pos[1]), (x_max, y_max), (x_min, y_max)]
        upper_x_min, upper_y_min = upper_diearea[0]
        upper_x_max, upper_y_max = upper_diearea[2]
        upper_width = upper_x_max - upper_x_min
        upper_height = upper_y_max - upper_y_min

        upper_opt_bufs = buffer_insertion_for_group(
            upper_half_nodes, upper_x_min, upper_y_min, upper_width, upper_height,
        )
        optimize_buf_nodes.extend(upper_opt_bufs)

    if lower_half_nodes:
        lower_diearea = [(x_min, y_min), (x_max, y_min), (x_max, CLK_pos[1]), (x_min, CLK_pos[1])]
        lower_x_min, lower_y_min = lower_diearea[0]
        lower_x_max, lower_y_max = lower_diearea[2]
        lower_width = lower_x_max - lower_x_min
        lower_height = lower_y_max - lower_y_min

        lower_opt_bufs = buffer_insertion_for_group(
            lower_half_nodes, lower_x_min, lower_y_min, lower_width, lower_height,
        )
        optimize_buf_nodes.extend(lower_opt_bufs)

    # 添加时钟源
    F.add_node('CLK', CLK_pos)

    # 确保缓冲器索引正确
    existing_buf_indices = [
        int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()
    ]
    current_buf_index = max(existing_buf_indices, default=0) + 1

    # 找到位于第一象限的代表缓冲器节点
    representative_node = None
    for node_name in optimize_buf_nodes:
        x, y = F.nodes[node_name].position
        if x > CLK_pos[0] and y > CLK_pos[1]:
            representative_node = node_name
            node_name_1 = node_name
        else:
            node_name_4 = node_name


    if representative_node:
        unit_vector, length = calculate_unit_direction_vector(CLK_pos, F.nodes[representative_node].position)
        d = F.MD_Dis(CLK_pos, F.nodes[representative_node].position)

        N = Best_N_of_BUF(d, die_width, die_height, unit_r, unit_c, max_rc, buf_delay)
        if N >= 1:
            buf_positions_first_quadrant = []
            for i in range(1, N + 1):
                pos = (CLK_pos[0] + unit_vector[0] * (length / (N + 1)) * i,
                       CLK_pos[1] + unit_vector[1] * (length / (N + 1)) * i)
                buf_positions_first_quadrant.append(pos)


            # 计算常数 c
            if len(buf_positions_first_quadrant) >= 1 and unit_vector[0] != 0:
                trans_buf_pos_1 = [0,0]
                trans_buf_pos_1[0] = buf_positions_first_quadrant[0][0] + buf_positions_first_quadrant[0][1] - \
                                     CLK_pos[1]
                trans_buf_pos_1[1] = CLK_pos[1]
                unit_vector, length = calculate_unit_direction_vector(trans_buf_pos_1, F.nodes[representative_node].position)

                c = (unit_vector[0] * trans_buf_pos_1[1] - unit_vector[1] * trans_buf_pos_1[0]) / unit_vector[0]
            else:
                c = 0

            buf_name = f'BUF{current_buf_index}'
            buf_14_name = buf_name
            current_buf_index += 1
            F.add_node(buf_14_name, trans_buf_pos_1)
            F.add_edge('CLK', buf_14_name)

            transformed_positions = []
            for pos in buf_positions_first_quadrant[1:]:
                trans_buf_pos = apply_non_linear_mapping(pos, unit_vector, c)
                transformed_positions.append(trans_buf_pos)

            last_buf_name = buf_14_name

            for pos in transformed_positions:
                buf_name = f'BUF{current_buf_index}'
                current_buf_index += 1
                F.add_node(buf_name, pos)
                F.add_edge(last_buf_name, buf_name)
                last_buf_name = buf_name

            F.add_edge(last_buf_name, node_name_1)


            pos_mirror_x = []
            for pos in transformed_positions:
                # 镜像到第四象限
                pos_mirror_x.append((pos[0], CLK_pos[1] - (pos[1] - CLK_pos[1])))

            last_buf_name = buf_14_name

            for pos in pos_mirror_x:
                buf_name = f'BUF{current_buf_index}'
                current_buf_index += 1
                F.add_node(buf_name, pos)
                F.add_edge(last_buf_name, buf_name)
                last_buf_name = buf_name

            F.add_edge(last_buf_name, node_name_4)
        else:
            for node_name in optimize_buf_nodes:
                F.add_edge('CLK', node_name)

    return F

# 在检查约束之前直接根据distance对上层进行查表插入
def initial_buffer_optimize(F, nodes_name_list, diearea):
    die_w = diearea[2][0]
    die_h = diearea[2][1]
    for node_name in nodes_name_list:
        # 创建 children 的静态副本
        children_items = list(F.nodes[node_name].children.items())
        for child_name, distance in children_items:
            num_buf = Best_N_of_BUF(distance, die_w, die_h, unit_r, unit_c, max_rc, buf_delay)
            if num_buf == 0:
                print(f"{node_name}与{child_name}初始无需添加buf")
                continue
            else:
                previous_node = node_name

                for i in range(int(num_buf)):
                    # 生成唯一的缓冲器名称
                    existing_buf_indices = [
                        int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()
                    ]
                    buf_index = max(existing_buf_indices, default=0) + 1
                    new_buf_name = f'BUF{buf_index}'

                    # 计算缓冲器位置（均匀分布）
                    buf_pos = (
                        F.nodes[node_name].position[0] + (F.nodes[child_name].position[0] - F.nodes[node_name].position[0]) * (i + 1) / (num_buf + 1),
                        F.nodes[node_name].position[1] + (F.nodes[child_name].position[1] - F.nodes[node_name].position[1]) * (i + 1) / (num_buf + 1)
                    )

                    # 创建新的缓冲器节点
                    F.add_node(new_buf_name, position=buf_pos)  # 确保 'position' 是正确的属性名

                    # 更新连接关系
                    F.add_edge(previous_node, new_buf_name)
                    previous_node = new_buf_name

                # 连接最后一个缓冲器到原来的子节点
                F.remove_edge(node_name, child_name)
                F.add_edge(previous_node, child_name)



def optimize_clock_tree(F, max_fanout, max_rc, buf_delay):
    """
    优化时钟树，满足约束条件，最小化延迟，记录优化曲线
    并调整BUF节点的位置以避免与FF和其他BUF节点重叠。

    参数：
    - F: 时钟树图结构，包含节点信息。
    - max_fanout: 最大扇出数。
    - max_rc: 最大RC值。
    - buf_delay: 缓冲器延迟。
    - BUF_SIZE: BUF节点的尺寸 (width, height)。
    - FF_SIZE: FF节点的尺寸 (width, height)。

    返回：
    - optimization_history: 记录每次迭代的优化结果，例如延迟偏斜 (skew)。
    """
    optimization_history = []
    iteration = 0


    # 提取所有以FF开头的节点的坐标，并构建KD-Tree
    ff_nodes = [node for node_name, node in F.nodes.items() if node_name.startswith('FF')]
    ff_positions = [node.position for node in ff_nodes]

    if ff_positions:
        ff_kdtree = KDTree(ff_positions)
    else:
        ff_kdtree = None  # 如果没有FF节点，跳过重叠检查

    while True:
        iteration += 1
        print(f"\n优化迭代 {iteration}")

        # 提取所有以BUF开头的节点
        buf_nodes = [ node_name for node_name in F.nodes if node_name.startswith('BUF') ]
        CLK_node = ['CLK']

        # 检查违规
        violations,  insert_positions = check_violations(
            F,
            max_fanout,
            max_rc,
            BUF_SIZE,
            FF_SIZE,
            ff_kdtree,
            ff_positions,
            buf_nodes,
            CLK_node
        )

        if not violations:
            print("所有BUF节点均满足约束，优化完成。")
            break  # 所有节点均满足约束，优化完成

        # 对于每个违反约束的BUF节点，进行相应的调整
        for node_name, violation_types in violations.items():
            node = F.nodes[node_name]

            if 'fanout' in violation_types:
                # 扇出过大，进行缓冲器插入
                insert_buffers_for_fanout(F, node_name, max_fanout)

            if 'rc' in violation_types:
                # net_rc 过大，进行缓冲器插入
                print(f"处理{node_name}")
                insert_buffer_for_net_rc(F, node_name, max_rc, diearea[2][0], diearea[2][1], unit_r, unit_c, buf_delay)
                print("down")

            if 'overlap' in violation_types:
                new_position = insert_positions[node_name]
                print(diearea)
                if new_position[0]*new_position[1] > 0 and abs(new_position[0]*new_position[1]) < diearea[2][0]*diearea[2][1]:
                    if new_position == (-1, -1):
                        print(f"{node_name}无法调节位置,原因：未找到")
                    else:
                        node.position = new_position
                        print(f"已调整BUF节点 {node.name} 的新位置: {new_position}")
                else:
                    print(f"{node_name}无法调节位置，原因：找到的点超过版图范围")

        # 计算延迟，记录优化过程
        calculate_delays(F, buf_delay, ['CLK'])
        max_latency, min_latency, avg_latency, skew = get_latency_statistics(F)
        optimization_history.append((iteration, skew))
        print(f"本次迭代延迟偏斜 (skew): {skew}")

    return optimization_history


def check_violations(F, max_fanout, max_rc, BUF_SIZE, FF_SIZE, ff_kdtree, ff_positions, buf_nodes, CLK_node):
    """
    检查时钟树中不满足约束的BUF节点，返回违反约束的节点及其违规类型。
    约束包括：
        - Fanout不超过max_fanout
        - RC值不超过max_rc
        - BUF节点周围的矩形范围内不能有FF节点
        - BUF节点之间不能重叠

    返回：
    - violations: 字典，键为BUF节点名称，值为违反的约束类型列表。
    """

    violations = {}
    insert_positions = {}

    # CLK节点只检查rc
    rc_nodes = buf_nodes + CLK_node
    for node_name in rc_nodes:
        node_violations = []
        # 检查RC约束
        rc_violation = False
        net_rc_value = F.get_net_rc(node_name)
        if net_rc_value > max_rc:
            node_violations.append('rc')
            rc_violation = True
            violations[node_name] = node_violations
            print(f"{node_name}rc有问题,值为{net_rc_value}")
            break  # 一旦发现RC违规，停止进一步检查子节点


    for node_name in buf_nodes:
        node_violations = []
        # 检查fanout约束
        if F.nodes[node_name].fanout > max_fanout:
            node_violations.append('fanout')
            # print("扇出有问题")

        other_buf_nodes = [node for node in buf_nodes if node != node_name]
        # 检查overlap
        overlap_violation, insert_position = check_near_overlap(F, node_name, ff_kdtree, ff_positions, other_buf_nodes, diearea, FF_SIZE,
                       BUF_SIZE)


        if overlap_violation == 1 :
            F.nodes[node_name].position = insert_position
            # node_violations.append('overlap')
            # insert_positions[node_name] = insert_position
            print(f"{node_name}有overlap，已经调节位置")


        if node_violations:
            violations[node_name] = node_violations
            break

    return violations, insert_positions


def insert_buffers_for_fanout(F, node_name, max_fanout):
    """
    对于扇出过大的节点，插入缓冲器
    """
    node = F.nodes[node_name]
    children = list(node.children.keys())
    F.nodes[node_name].children = {}
    F.nodes[node_name].fanout = 0
    F.nodes[node_name].net_rc = 0
    buf_index = max([int(name[3:]) for name in F.nodes if 'BUF' in name] + [0]) + 1

    for i in range(0, len(children), max_fanout):
        group = children[i:i + max_fanout]
        group_positions = [F.nodes[child].position for child in group]
        group_center = F.cal_center(group_positions)
        new_buf_name = f'BUF{buf_index}'
        buf_index += 1
        F.add_node(new_buf_name, group_center)
        F.add_edge(node_name, new_buf_name)

        for child in group:
            F.remove_edge(node_name, child)
            F.add_edge(new_buf_name, child)


def insert_buffer_for_net_rc(F, node_name, max_rc, die_w, die_h, r, c, buf_delay):
    """
    对于 net_rc 过大的边，插入缓冲器。缓冲器数量由 Best_N_of_BUF 函数计算得出。

    参数:
        F (ClockTree): 时钟树对象，包含所有节点和边的信息。
        node_name (str): 需要插入缓冲器的节点名称。
        max_rc (float): 最大 RC 值约束。
        die_w (int): 版图的宽度。
        die_h (int): 版图的高度。
        r (float): 线路电阻。
        c (float): 线路电容。
        buf_delay (float): 单个缓冲器的延迟。
    """
    if node_name not in F.nodes:
        raise KeyError(f"节点 {node_name} 不存在于图中")

    node = F.nodes[node_name]
    net_rc_value = F.get_net_rc(node_name)
    print(f"节点 {node_name} 原始 net_rc 为 {net_rc_value}")

    while net_rc_value > max_rc:
        if not node.children:
            raise ValueError(f"节点 {node_name} 没有子节点，无法插入缓冲器")

        # 选择距离最大的子节点
        max_distance = -1
        max_child_name = None
        for child_name, distance in node.children.items():
            if child_name not in F.nodes:
                raise KeyError(f"子节点 {child_name} 不存在于图中")

            # 如果已经存储了距离，可以直接使用，否则重新计算
            # 假设 children 存储的是距离
            current_distance = distance  # 或者 F.MD_Dis(node.position, F.nodes[child_name].position)
            if current_distance > max_distance:
                max_distance = current_distance
                max_child_name = child_name

        if max_child_name is None:
            raise ValueError(f"节点 {node_name} 没有有效的子节点")

        # 获取子节点的信息
        child_node = F.nodes[max_child_name]
        # 这里假设 node.children 存储的是距离，无需重新计算
        distance = max_distance

        # 计算需要插入的缓冲器数量
        N = Best_N_of_BUF(
            d=distance,
            die_w=die_w,
            die_h=die_h,
            r=r,
            c=c,
            max_rc=max_rc,
            buf_delay=buf_delay
        )
        print(f"为节点 {node_name} 和子节点 {max_child_name} 插入 {N} 个缓冲器")

        if N == 0:
            print(f"无需为节点 {node_name} 和子节点 {max_child_name} 插入缓冲器,但插入1个")
            # sys.exit(1)
            N = 1

        previous_node = node_name

        for i in range(N):
            # 生成唯一的缓冲器名称
            existing_buf_indices = [
                int(name[3:]) for name in F.nodes if name.startswith('BUF') and name[3:].isdigit()
            ]
            buf_index = max(existing_buf_indices, default=0) + 1
            new_buf_name = f'BUF{buf_index}'

            # 计算缓冲器位置（均匀分布）
            buf_pos = (
                node.position[0] + (child_node.position[0] - node.position[0]) * (i + 1) / (N + 1),
                node.position[1] + (child_node.position[1] - node.position[1]) * (i + 1) / (N + 1)
            )

            # 创建新的缓冲器节点
            # new_buf_node = ClockTreeNode(new_buf_name, buf_pos)
            F.add_node(new_buf_name, buf_pos)

            # 更新连接关系
            F.add_edge(previous_node, new_buf_name)
            previous_node = new_buf_name

        # 连接最后一个缓冲器到原来的子节点
        F.remove_edge(node_name, max_child_name)
        F.add_edge(previous_node, max_child_name)

        # 更新 net_rc 值
        net_rc_value = F.get_net_rc(node_name)
        print(f"节点 {node_name} 新 net_rc 为 {net_rc_value}")

    print(f"{node_name}rc调节完成")



if __name__ == '__main__':
    pid = os.getpid()
    print(f"当前脚本的PID是: {pid}")
    start_time = time.time()
    # 转换 FF 的坐标为中心点
    FF_POS = FF_pos_trans(FF_POS)

    # 创建自定义时钟树
    F = ClockTree(unit_r, unit_c)
    FF_nodes = []
    # 添加 FF 节点
    for FF_name, FF_pos in zip(FF_NAME, FF_POS):
        F.add_node(FF_name, FF_pos)
        FF_nodes.append(FF_name)


    # 执行FF的聚类
    clusters, clusters_center = kmeans_clustering(F, FF_nodes, max_fanout, max_rc)
    print(f"最底层聚类数量: {len(clusters)}")

    # # 读取保存好的FF聚类，用于调试代码时缩短时间
    # clusters, clusters_center = load_clusters(clusters_path='clusters/case8/clusters.pkl', centers_path='clusters/case8/clusters_center.pkl')

    # 插入缓冲器并连接到聚类中的所有 FF 节点
    buffer_nodes_level0 = Insert_BUF_of_Cluster_FF(F, clusters, clusters_center)
    print(f"最底层缓冲器数量: {len(buffer_nodes_level0)}")
    # 绘制level0节点
    plot_BUF_nodes_level(F, buffer_nodes_level0, diearea, 0)

    # # 执行BUF的一次聚类
    # clusters, clusters_center = kmeans_clustering(F, buffer_nodes_level0, max_fanout, max_rc)
    # print(f"倒数第二层聚类数量: {len(clusters)}")
    #
    # buffer_nodes_level1 = Insert_BUF_of_Cluster_BUF(F, clusters, clusters_center)
    # print(f"倒数第二层缓冲器数量: {len(buffer_nodes_level1)}")
    # plot_BUF_nodes_level(F, buffer_nodes_level1, diearea, 1)

    F = initial_buffer_insertion(F, buffer_nodes_level0, CLK_pos, diearea, [64, 16, 4, 1])
    # 绘制所有buf
    plot_BUF_nodes_all(F, diearea)

    # sys.exit(0)

    # 计算初始延迟和 skew
    calculate_delays(F, buf_delay, ['CLK'])
    ori_max_latency, ori_min_latency, ori_avg_latency, ori_skew = get_latency_statistics(F)

    # 优化时钟树，满足约束，最小化延迟，记录优化过程
    optimization_history = optimize_clock_tree(F, max_fanout, max_rc, buf_delay)

    # 绘制优化曲线
    plot_optimization_curve(optimization_history)

    # 写入 solution.def 文件
    write_solution_def(F, diearea, FF_SIZE, BUF_SIZE, CLK_pos, filename='solution.def')

    # 转换坐标为整型
    F.trans_pos_int()

    # 获取 fanout 和 net_rc 信息
    print_buf_clk_info(F)

    # 打印初始信息
    print(f"初始 Max Latency: {ori_max_latency:.3f} ns")
    print(f"初始 Min Latency: {ori_min_latency:.3f} ns")
    print(f"初始 Average Latency: {ori_avg_latency:.3f} ns")
    print(f"初始 Skew: {ori_skew:.3f} ns")

    # 计算最终的延迟
    calculate_delays(F, buf_delay, ['CLK'])
    max_latency, min_latency, avg_latency, skew = get_latency_statistics(F)
    print(f"优化后 Max Latency: {max_latency:.3f} ns")
    print(f"优化后 Min Latency: {min_latency:.3f} ns")
    print(f"优化后 Average Latency: {avg_latency:.3f} ns")
    print(f"优化后 Skew: {skew:.3f} ns")


    # 计算最远FF的最小Latency（近似）
    D = abs(F.nodes['CLK'].position[0]-diearea[2][0])+abs(F.nodes['CLK'].position[1]-diearea[2][1])
    T = buf_delay
    k = 0.69*0.5*unit_r*unit_c
    N = D*sqrt(k/T)-1
    max_L_min = 2*D*sqrt(k*T)-T
    if N % 1 == 0:
        print(f"{N}为整数，最远FF的最小延时近似为：{max_L_min} ns，此时插入的BUF数量为：{N}")
    else:
        N1 = int(N)
        L1 = k*math.pow(D, 2)/(N1 + 1)+N1*T
        print(f"以{N1}个buf插入时，最远FF的最小延时近似为：{L1} ns")
        N2 = int(N)+1
        L2 = k * math.pow(D, 2) / (N2 + 1) + N2 * T
        print(f"以{N2}个buf插入时，最远FF的最小延时近似为：{L2} ns")
        L = min(L1, L2)
        print(f"因此最远FF的最小延时近似为：{L} ns")


    # skew数据分析
    delay_skew_analysis(F, die_w=die_width, die_h=die_height)

    # 记录程序结束时间
    end_time = time.time()

    # 计算总运行时间
    total_time = end_time - start_time
    print(f"程序的总运行时间为: {total_time:.2f} 秒")

