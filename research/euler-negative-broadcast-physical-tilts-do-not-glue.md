# Negative correlation: marginal tilt feasibility does not glue

The positive-correlation [interior mesh construction](shannon-broadcast-attainable-interior-optimal-tilts.md) uses monotonicity to put the required constant side field inside its attainable interval. With a decreasing update, this fails even in a homogeneous tree.

Take d=3, p=49/50, q=3/5. Write f(x)=log[(q+(1−q)e^x)/(1−p+p e^x)] and ρ=max |f'|. In likelihood-ratio coordinates z=e^x, the full-boundary update is
```
F(z)=((30+20z)/(1+49z))³.
```
The lower and upper endpoints at each height update by applying F to the opposite endpoint; they start at 0 and infinity. Since F(100)<1/10 and F(1/10)>100, induction places [1/10,100] inside every physical interval, hence also inside its limit. The unique derivative maximizer has z*=sqrt(3/98), strictly inside that interval.

Nevertheless a constant optimal spine would require a side log-field e*=x*−f(x*)=log(1/20). Any real side field e is a sum of two values of f and satisfies exp(e)≥(20/49)²>1/20. So two consecutive optimal fields x* cannot occur. More precisely all internal spine fields lie in a fixed compact interval (each of three incoming messages is bounded). The transition x'=f(x)+e with e in the compact interval [2 log(20/49),2 log 30] defines a compact set of consecutive pairs. The continuous product |f'(x)f'(x')| has a maximum M strictly less than ρ², since equality requires (x,x')=(x*,x*), which is infeasible. Grouping the spine edges two at a time gives uniform worst-history next-read TV at most C M^(n/2). The unread terminal field is 0 and obeys the same boundedness. This is a strict exponential gap below the marginal ceiling.

Thus the sign of the transportation matters: an interval that contains the optimum at *every* height still may not let even two adjacent optima coexist. This neither identifies the exact signed rate nor prices typical transcripts.
