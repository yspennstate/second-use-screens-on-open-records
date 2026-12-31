import runpy, sys
sys.argv = ['run_grid.py', '20000', '0.6']
runpy.run_path('run_grid.py', run_name='__main__')
