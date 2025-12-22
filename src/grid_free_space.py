from shapely.geometry import box, Polygon, MultiPolygon
from shapely.ops import unary_union

import numpy as np
from math import sqrt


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

    print(f"当前BUF可选点个数为{len(valid_positions)}")

    avg_latency = []
    for pos in valid_positions:
        F.nodes[node_name].position = pos
        latency = [F.nodes[child_name].delay for child_name in F.nodes[node_name].children.keys()]
        avg_latency.append(np.mean(latency))

    min_index = avg_latency.index(min(avg_latency))
    best_position = valid_positions[min_index]

    return best_position
