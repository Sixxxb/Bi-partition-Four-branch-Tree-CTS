import os

def find_constraints_file(folder_path):
    # 遍历文件夹中的文件
    for root, dirs, files in os.walk(folder_path):
        for file in files:
            if file == 'constraints.txt':
                return os.path.join(root, file)
    return None


def read_constants_from_txt(file_path):
    constants = {}
    with open(file_path, 'r') as file:
        for line in file:
            # 忽略空行和注释行
            if line.strip() and not line.strip().startswith('#'):
                key, value = line.strip().split('=')
                constants[key.strip()] = float(value.strip())
    return constants


# 在主程序中使用
def load_constants_from_folder(folder_path):
    # 查找constraints.txt文件
    constraints_file = find_constraints_file(folder_path)

    if constraints_file:
        # 如果找到文件，读取其中的常量
        constants = read_constants_from_txt(constraints_file)

        # 访问并存储常量
        NET_UNIT_R = constants.get('net_unit_r')
        NET_UNIT_C = constants.get('net_unit_c')
        MAX_NET_RC = constants.get('max_net_rc')
        MAX_FANOUT = constants.get('max_fanout')
        BUFFER_DELAY = constants.get('buffer_delay')

        # 输出结果
        # print(f"NET_UNIT_R: {NET_UNIT_R}")
        # print(f"NET_UNIT_C: {NET_UNIT_C}")
        # print(f"MAX_NET_RC: {MAX_NET_RC}")
        # print(f"MAX_FANOUT: {MAX_FANOUT}")
        # print(f"BUFFER_DELAY: {BUFFER_DELAY}")
        return (NET_UNIT_R, NET_UNIT_C, MAX_NET_RC,
                MAX_FANOUT, BUFFER_DELAY)
    else:
        print("未找到 constraints.txt 文件")



