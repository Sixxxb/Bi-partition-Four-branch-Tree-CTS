# 程序路径确定
请先找到名称为cts_solver的程序，确保cts_solver程序权限为可执行

# 电路文件和约束文件确定
可以创建一个名为case{x}的文件夹，放在submission文件夹下，将problem.def和constraints.txt放在case{x}文件夹下中。若有该文件夹，可以指定solution.def文件输出到该case的文件夹下。

# 文件架构
/eda240209_submission/submission/
|_ cts_solver
|_ case{x}
    |_ problem.def
    |_ constraints.txt

# 运行方式
通过以下格式来运行cts_solver：
${cts_solver全路径} -def_file {电路def文件全路径} -constraint {约束文件全路径} -output {输出文件全路径}

# 运行过程
在服务器中运行时，速度可能较慢，程序共有4个Step，请耐心等待程序执行完成。在执行过程中，若显示"CTS Completed"则说明程序已经运行完毕。运行的流程应该如下所示：
Begin CTS
Step: 1/4
Step: 1/4 Completed!
Step: 2/4
Step: 2/4 Completed!
.....
CTS Completed!

# 示例指令
假设已存在/submission/case1，指令如下：
./cts_solver -def_file /home/eda240209_submission/case1/problem.def -constraint /home/eda240209_submission/case1/constraints.txt -output /home/eda240209_submission/case1/solution.def

# 输出查看
在你指定的{输出文件全路径}中查看solution.def，使用cts_checker程序生成report
/home/public/cts_checker {输出文件所在文件夹路径} 
示例：/home/public/cts_checker /home/eda240209_submission/case1
执行后，会在该文件夹下产生一个report。
