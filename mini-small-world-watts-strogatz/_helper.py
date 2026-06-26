
import os
base = r"F:\nano-everything\mini-complex-control-theory\27. mini-network-science\mini-small-world-watts-strogatz\src"

content = open(os.path.join(base, 'graph_core.c')).read()
print(f'graph_core.c: {len(content)} chars, ~{content.count(chr(10))} lines')
