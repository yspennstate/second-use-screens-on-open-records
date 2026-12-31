import runpy, sys
sys.argv = ['run_grid.py', '500', '0', '0.3', '0.6']
runpy.run_path('run_grid.py', run_name='__main__')
