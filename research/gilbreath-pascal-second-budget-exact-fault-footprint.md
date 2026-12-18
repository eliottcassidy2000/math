# The second-budget extremizers have an exact degree footprint

The [second-threshold classification](https://github.com/eliottcassidy2000/math/blob/88b3fcb36af73fc77298d38afdeaea2488e10e80/research/gilbreath-pascal-second-optimal-fault-budget.md) says the extremizing polynomial is Q=P_S(1+x+m), where P_S=∏(1+t_i) over d−1 high variables, x is a high singleton, and m uses at least one further high variable and no variable from S or x. For the actual fault mask F=1+Q, mark the degree of each fault by z and the number of low variables in that fault by y. If m has a high variables and b low variables, the complete profile is

    W(z,y) = (1+z)^(d−1) [1+z+z^(a+b)y^b] − 1.

This counts faults by which precision class they touch, not just by their total number. The three monomial banks are disjoint before deleting the constant because no monomial in P_S uses x or one of the variables of m. Hence there is no cancellation in the formula.

Let p=k−h and r=p−d+1. The number of masks with a given ordered count pair (a,b), for a≥1 and b≥0, is

    binom(p,d−1) r binom(r−1,a) binom(h,b),

except for (a,b)=(1,0), where the answer is binom(p,d−1) binom(r,2). The exception identifies the two singleton choices exchanged by writing x or m first. All other choices are distinguished by the classification: the unique factor P_S is read off by the variables whose setting to one kills Q, and the unique singleton among the two active terms identifies x.

Two consequences are exact:
* If b=0, every fault is supported entirely on high coordinates. If b>0, **exactly 2^(d−1)** faults touch the low coordinates, and each uses the same low-variable set; there are no intermediate low-contact counts at this minimum non-subcube budget.
* The largest fault degree is d−1+a+b. Thus imposing a hard cap on fault degree means keeping exactly the pairs with a+b at most cap−d+1. In particular degree at most d forces both active terms to be high singletons, leaving precisely binom(p,d−1) binom(r,2) masks. It never permits a hidden low-coordinate contact.

This is a marked footprint theorem for the exact synthetic gate model, not a cooling threshold for prime-derived rows.
