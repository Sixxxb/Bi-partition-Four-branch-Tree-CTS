import re
import os
import numpy as np

def find_problem_def_file(folder_path):
    for root, dirs, files in os.walk(folder_path):
        for file in files:
            if file.lower() == 'problem.def':
                return os.path.join(root, file)
    return None


def read_problem_def(folder_path):
    file_path = find_problem_def_file(folder_path)

    if not file_path:
        print("problem.def 文件未找到！")
        return None

    data = {
        'units': None,
        'diearea': [],
        'ff_size': None,
        'buf_size': None,
        'clk_coord': None,
        'components': []
    }

    if not os.path.isfile(file_path):
        raise FileNotFoundError(f"文件 {file_path} 不存在！")

    with open(file_path, 'r') as file:
        for line in file:
            line = line.strip()

            if not line or line.startswith(';'):
                continue

            if line.startswith('UNITS'):
                match = re.match(r'UNITS\s+DISTANCE\s+MICRONS\s+(\d+)', line)
                if match:
                    data['units'] = int(match.group(1))
                else:
                    print("units匹配失败")

            elif line.startswith('DIEAREA'):
                match = re.match(
                    r'DIEAREA\s+\(\s+(\d+)\s+(\d+)\s+\)\s+\(\s+(\d+)\s+(\d+)\s+\)\s+\(\s+(\d+)\s+(\d+)\s+\)\s+\(\s+(\d+)\s+(\d+)\s+\)\s+;'
,line)
                if match:
                    diearea_coords = [(int(match.group(i)), int(match.group(i + 1))) for i in range(1, 9, 2)]
                    data['diearea'] = diearea_coords
                else:
                    print("diearea匹配失败")

            elif line.startswith('FF'):
                match = re.match(r'FF\s+\(\s+(\d+)\s+(\d+)\s+\)', line)
                if match:
                    data['ff_size'] = (int(match.group(1)), int(match.group(2)))
                else:
                    print("ff匹配失败")

            elif line.startswith('BUF'):
                match = re.match(r'BUF\s+\(\s+(\d+)\s+(\d+)\s+\)', line)
                if match:
                    data['buf_size'] = (int(match.group(1)), int(match.group(2)))
                else:
                    print("buf匹配失败")

            elif line.startswith('CLK'):
                match = re.match(r'CLK\s+\(\s+(\d+)\s+(\d+)\s+\)', line)
                if match:
                    data['clk_coord'] = (int(match.group(1)), int(match.group(2)))
                else:
                    print("clk匹配失败")

            elif line.startswith('COMPONENTS'):
                match = re.match(r'COMPONENTS\s+(\d+)', line)
                if match:
                    count = int(match.group(1))
                    data['components'] = {'count': count}
                else:
                    print("components num匹配失败")

            elif line.startswith('-'):
                match = re.match(r'-\s*(\w+)\s+(\w+)\s+\(\s+(\d+)\s+(\d+)\s+\)', line)
                if match:
                    component = match.group(1)
                    coord = (int(match.group(3)), int(match.group(4)))
                    data['components'][component] = coord
                else:
                    print("components匹配失败")

    return data

def print_info(folder_path):
    problem_data = read_problem_def(folder_path)
    print("Units (Microns -> Nanometers):", problem_data['units'])
    print("Die Area Coordinates (in nm):", problem_data['diearea'])
    print("FF Size (in nm):", problem_data['ff_size'])
    print("BUF Size (in nm):", problem_data['buf_size'])
    print("CLK Coordinate (in nm):", problem_data['clk_coord'])
    print("Components Count:", problem_data['components'].get('count', 'N/A'))
    for component, coords in problem_data['components'].items():
        if component != 'count':
            print(f"{component} Location (in nm):", coords)

def get_data(folder_path):
    data = read_problem_def(folder_path)
    diearea_coords = data.get('diearea', [])  # 读取floorplan的四个角
    FF_size = data.get('ff_size', (0, 0))
    BUF_size = data.get('buf_size', (0, 0))
    components = data.get('components', {})
    root_pos = data.get('clk_coord', (0, 0))

    FF_count = components['count']
    FF_pos = np.zeros([FF_count, 2])  # 读取FF的位置，其中components['count']是FF数量
    components_keys = list(components.keys())
    FF_name = [(key) for key in components_keys[1:]]

    ffs = [] # FF单元列表，用作二维运算

    i = 0
    for component, coord in components.items():
        if component.startswith('FF'):
            x, y = coord
            FF_pos[i, 0], FF_pos[i, 1] = x, y
            i = i + 1
            w, h = FF_size
            ffs.append((x, y, x + w, y + h))
    return diearea_coords, BUF_size,FF_size, FF_count, FF_name, FF_pos, root_pos, ffs

# 使用示例
# folder_path = 'cts_problems/problem1'
# #folder_path = 'cts_problems/cts_problems/problem1'
# try:
#     problem_data = read_problem_def(folder_path)
#     print("Units (Microns -> Nanometers):", problem_data['units'])
#     print("Die Area Coordinates (in nm):", problem_data['diearea'])
#     print("FF Size (in nm):", problem_data['ff_size'])
#     print("BUF Size (in nm):", problem_data['buf_size'])
#     print("CLK Coordinate (in nm):", problem_data['clk_coord'])
#     print("Components Count:", problem_data['components'].get('count', 'N/A'))
#     # for component, coords in problem_data['components'].items():
#     #     if component != 'count':
#     #         print(f"{component} Location (in nm):", coords)
# except FileNotFoundError as e:
#     print(e)

