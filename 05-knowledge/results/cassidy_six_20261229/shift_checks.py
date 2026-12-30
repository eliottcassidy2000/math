"""Exact parameter margins for the enlarged pair deletion."""
from fractions import Fraction as F

width = F(9,16)
time_min, time_max = F(5,8), F("1.04")
lo, hi = time_min-F(1,2), time_max+width-F(1,2)
saving = width-F(1,2)
assert lo/2 == saving
for x in [F(0),F(1,8)]:
    length = (1-x)/2
    need = saving-x/2
    assert hi<4*length and 6*hi/7-3*length/7<3*length
    margins = (length/8-need,(4*length-hi)/14-need)
    assert min(margins)>=0
    print("log_M d",x,"intermediate and high margins",*margins)
assert width-1 < -F(1,4) and width-F(1,8)<F(1,2)
tails = [F(1,2)+80*saving-c for c in (27*(1-time_min),600*(time_max-F("1.03")))]
assert max(tails)<0
print("tails",*tails)
components = [F(2-l,4)+F(l-1,16)+F(l,320) for l in range(3,161)]
assert max(components)<0
print("worst connected component from size 3",max(components))
for beta in [F(".006121720899970"),F(".006121720899971")]:
    a = 2*beta/67+F(2,10**12)
    y = F(".999")*beta/F("76.9")
    assert y > beta/77+F(1,10**13)
    assert F("76.9")*y<beta and 78*y-(1-y)/2 < beta
    assert a*160000>1-y>F(40,41)>a
print("new high cutoff and block inequalities passed")
