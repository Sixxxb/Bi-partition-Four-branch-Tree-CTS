import sys

from no_change_function import *

from collections import deque

from grid_free_space import *



# 检查overlap并对违规buf给出可选择点
def check_near_overlap(F, node_name, ff_kdtree, ff_positions, other_buf_nodes, diearea, FF_SIZE, BUF_SIZE):

    original_position = F.nodes[node_name].position
    # print(f"BUF节点 {node_name} 的原始位置: {original_position}")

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

        # print(f"{node_name}的搜索半径为{radius}")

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
        # print(f"重叠区域的面积: {intersection.area}")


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
                radius = radius0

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

                if not F.nodes[node_name].children:
                    # 处理没有子节点的情况
                    print(f"当前处理的BUF是{node_name}，没有子节点")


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
                    # print(f"一对一buf{node_name}未在45度线上找到合适点，将在范围内进行网格遍历")
                    insert_position = find_insert_position_bfs(node_name, free_space, original_position, buf_width, buf_height, step_size_net)

                    radius = radius0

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
        # print(f"{node_name}不重叠")

    return violation, insert_position






