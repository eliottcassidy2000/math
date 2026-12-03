"""Closed horizontal walk traces on the two actual five-sheeted covers."""
import json
from pathlib import Path
from voltage import graph, steiner_graphs


def trace789(adj):
    totals = [0, 0, 0]
    for v in range(len(adj)):
        row = [int(j == v) for j in range(len(adj))]
        powers = [row]
        for _ in range(5):
            row = [sum(row[j] for j in nbr) for nbr in adj]
            powers.append(row)
        for i, m in enumerate((7, 8, 9)):
            totals[i] += sum(a*b for a,b in zip(powers[m//2],powers[(m+1)//2]))
    return totals


if __name__ == "__main__":
    adj = steiner_graphs()[0][1]
    edges = [(v,w) for v,row in enumerate(adj) for w in sorted(row) if v<w]
    base = trace789(adj)
    assert base == [9676800, 101319680, 994775040]
    print("Base adjacency traces at 7, 8, 9:", base)
    certs = json.loads(Path(__file__).with_name("voltage_gewirtz.json").read_text())
    for i_class, c in enumerate(certs["classes"]):
        horizontal = [(5*v+i, 5*w+(a*i+b)%5)
                      for (v,w),a,b in zip(edges,map(int,c["slopes"]),map(int,c["offsets"]))
                      for i in range(5)]
        values = trace789(graph(5*len(adj),horizontal))
        delta = [x-y for x,y in zip(values,base)]
        assert delta == [0, (15853280, 15923280)[i_class], 0]
        print("Horizontal cover minus base at these lengths:", delta)
