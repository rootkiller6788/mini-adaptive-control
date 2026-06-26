import os, sys
def w(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fp:
        fp.write(content)
    return len(content.splitlines())

total_lines = 0
