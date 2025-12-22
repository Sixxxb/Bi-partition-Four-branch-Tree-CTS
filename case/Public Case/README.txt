
/home/public/cts_problems/ contains several testcases, you can check your program as follow steps:

1) copy problem folder into your home directory, make sure file structure is:
/home/xxx/problem1/
|_ constraints.txt
|_ problem.def
|_ solution.def
 
2) check format
/usr/bin/python3 /home/public/CheckFormat.py /home/xxx/problem1

3) check solution results
/home/public/checker /home/xxx/problem1
reports will be written into  /home/xxx/problem1/report.txt

4) dump more data 
/home/public/checker /home/xxx/problem1 -dump_latency any -dump_overlap_figure any -dump_max_fanout any -dump_max_rc any -dump_out_of_floorplan
more data will be written into /home/xxx/problem1/*.txt

5)
more usage:
/home/public/checker -h 


/home/public/cts_problems/example_problem/ is the example from the official document, you can check calculate methods with it.
/home/public/cts_problems/case1/ contains a random solution, for your reference.
case1~case10 have 100k~200k FFs, and constraints are like final test, you can refine your program use these cases.

