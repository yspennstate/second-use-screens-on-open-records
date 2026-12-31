import sys, os
print(sys.version)
for m in ("numpy", "scipy"):
    try:
        mod = __import__(m)
        print(m, mod.__version__)
    except Exception as e:
        print(m, "missing", e)
print(os.cpu_count())
