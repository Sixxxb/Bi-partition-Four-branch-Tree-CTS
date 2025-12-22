#!/bin/bash

# 运行 cts_solver 和 cts_checker 对每个 case 执行批处理
for i in {1..3}
do
    # 定义文件路径
    def_file="./pre_case/case$i/problem.def"
    constraint_file="./pre_case/case$i/constraints.txt"
    output_file="./pre_case/case$i/solution.def"
    checker_file="/home/public/cts_checker"
    submission_file="/home/eda240209_submission/submission/pre_case/case$i"
    
    # 运行 cts_solver
    ./cts_solver -def_file "$def_file" -constraint "$constraint_file" -output "$output_file"
    echo "Completed cts_solver for case$i"
    
    # 运行 cts_checker
    "$checker_file" "$submission_file"
    echo "Completed cts_checker for case$i"
done
