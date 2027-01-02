import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))                     # reference.py
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")))   # the package, when not installed
