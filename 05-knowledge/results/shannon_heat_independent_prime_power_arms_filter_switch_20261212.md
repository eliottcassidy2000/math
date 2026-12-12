# Shared heat filters: exact compatibility switch along the 5-power tower

This extends [Hardy's conductor-65 surcharge](https://github.com/eliottcassidy2000/math/commit/9f5f920ac94b19177eee60706b4c8dc1be5842be) by ruling out mixed-conductor savings structurally and finding the exact switch along the tower. All costs count visible fixed sites in the actual odd regular-block model.

Let K be the cubic field of conductor 13. For e≥1 put F_e=K·Q(zeta_(5^e))^+. Then its exact cost is
```
min(130+5^(e+1), 546+5^e).
```
It is cheaper to share the 5-filter at e=1,2, and cheaper to exclude 5 from the filter at e>=3. The first three prices are 155, 255 and 671. By comparison, for any odd prime q other than 5 or 13 with q^e>3, K·Q(zeta_(q^e))^+ costs exactly 130+q^e, with no surcharge.

## Projection to independent prime-power arms

More generally suppose the target field is the compositum of fields of primitive prime-power conductors m_i on pairwise distinct primes. Its stabilizer is a product across these independent factors. Each m_i divides some used reduced conductor k, since that prime-power depth is present in the primitive target conductor. On such a k select one occupied stabilizer orbit of signed phases. For each block in that orbit write its original size as k g, and replace it by size m_i g at the same multiplicity, retaining the common filter G. Since gcd(k,G/g)=1, the replacement has reduced conductor m_i and exactly the projected signed phase. The stabilizer orbit projects uniformly onto one local orbit; the weighted profile there therefore has precisely the desired local stabilizer. Its total fixed mass is scaled by m_i/k.

Select one such projection for each i. If one original orbit is selected several times, its rebuilt copies cost in total at most its original mass: the distinct m_i dividing k are pairwise coprime odd integers ≥3, so their sum is at most their product, which divides k. If it is selected once, m_i≤k suffices. Discard all unselected visible orbits. Thus some optimum consists entirely of single prime-power arms **without changing G**, even when arbitrary composite reduced conductors are allowed. The shared-filter compatibility constraint survives; mixed conductors cannot buy a discount. This argument is specific to independent prime-power factors, not a claim that all real cyclotomic subfields decompose in this way.

## The cost of forbidding 5 on the cubic arm

In normalized odd multipliers the signed pairs at conductor 13 are {1,5}, {2,3}, {4,6}. A filter prime v_13>0 only gives a common p-power multiplier and cannot improve the cost. With no restriction, the least common sum is 5, giving 130. If 5∤G, none of the individual odd multipliers may be divisible by 5. The first pair can reach weight 21 using twenty-one copies of multiplier 1 against multiplier 21 (signed class 5); it cannot do better because the smaller signed-class-5 multiplier is 5, forbidden. For pair {2,3}, the class-2 allowed values below 21 consist of 11 only (15 is forbidden), whereas class 3 can use only 3 below 21 (the next positive odd representative is 23). Their sums cannot agree below 21. For pair {4,6}, the attainable positive weights below 21 are {9,17,18} and {7,14,19}, respectively. Thus the unrestricted minimum under 5∤G is exactly 2·13·21=546, attained with G=21.

A single reduced conductor 5^e phase has to occupy an original size divisible by 5^(e+v_5(G)), and one such block attains the lower bound. Under 5|G the cubic arm can cost 130 and the other costs at least 5^(e+1); G=5 attains both. Under 5∤G their exact simultaneous costs are 546 and 5^e, attainable together at G=21. Comparing the two gives the stated switch when 4·5^e crosses 416. For the different prime q the standalone cubic filter G=5 is already coprime to q, so both lower bounds are simultaneously attained. The excluded q^e=3 is trivial, since Q(zeta_3)^+=Q and no additional arm is required.
