# Removing the rival raw planes from the 11/6 one-error limit

Use a repeated Collatz section $F(x)=Q(ax+b)$ with $a$ odd, and $A(x)=3x+8$ on the same raw heaps. A uniform ordered XOR-zero raw quartet has the form $(x,x\oplus d,x\oplus e,x\oplus d\oplus e)$ with independent uniform $x,d,e$. Let $L_H=2^H\Pr(\operatorname{wt}(\bigoplus F)=1)$ and $U_H$ be the part in which the four $A(x_i)$ **fail** their XOR test. For $F=Q((x-2)/9)$ those $A(x_i)$ are precisely the other candidate's inverse raw addresses for the same outputs. For $F=Q$ they are a specified affine filter on the native raw quartet.

**PROVED.** The lower limits of $U_H/H^2$ and $L_H/H^2$ agree, and so do their upper limits, without a linear-growth hypothesis. One may further require a nondegenerate interlaced raw plane and interlacing in each of the four single-bit repairs of the output without changing either limit. Thus the native $11/3$ conjecture is equivalent to the $11/6$ limit on this smaller positive set. If $E_H(F)=O(H)$, the part discarded by the $A$ test is $O(H)$ before division by $H^2$. The coefficient on the retained set remains open. [Previous one-error equivalence](RATIONAL-DOMINANCE-TENSOR.md) · [Four repaired interlacing tests and their unconditional bound](INTERLACED-ONE-ERROR.md)

### Stable counts at each individual pair of XOR directions

For a specified finite syndrome $s$ of odd weight supported in bits $0,\ldots,j-1$, set
$$
 N_h(d,e;s)=\#\{x<2^h:\text{ the four }F\text{-outputs at the given }(x,d,e)\text{ XOR to }s\}.
$$
For **every** $h\ge j$ and **every** pair of mask lifts $(d',e')$ to width $h+1$,
$$
               N_{h+1}(d',e';s)=N_h(d,e;s).
$$
To prove this, pair the passing basepoints $x$ modulo $2^h$ by the common top-bit translation $x\mapsto x\oplus2^{h-1}$. On all four addresses the low syndrome stays $s$, and the next combined bit flips by the [odd-syndrome sign theorem](RATIONAL-DOMINANCE-TENSOR.md#odd-weight-output-errors-have-a-constant-normalized-count-in-the-native-problem). Free bits of the four raw addresses at position $h$ XOR to zero and have no effect on the next verdict. Half of the paired basepoints qualify for each lift, with two choices of the unused high bit of $x$. This proves the formula. Conditional on this full syndrome at width $H$, the high bits of $d,e$ from position $j$ on are therefore exactly independent fair bits, also after conditioning on the lower masks. No claim of independence from the high basepoint digits is needed.

### A short forbidden word for ordinary tripling

At a given raw bit, the four corner bits up to common complementation are one of $0000,0011,0101,0110$, named $0,1,2,3$. The last two degrees of freedom are the independent direction bits. Ordinary $3x+8$ has carries $c_i$ updated by $c_i' =\lfloor(3u_i+c_i)/2\rfloor$. A passing position requires even $\sum c_i$. Starting from 8, all carries are in $\{0,1,2,3\}$ from position three on. Start with every even-sum labeled carry vector in this cube. For each specified direction pattern try both orientations and retain all next even-sum vectors. The successive numbers of possible vectors on the word $0,1,2,3$ are **40, 18, 8, 0**. Thus no common orientation of the four heaps can survive this word and the following carry test. The four steps can be checked by the [finite replay](cubic_directions.py).

For quantitatively sharper decay, let $a_l$ count the length-$l$ direction words compatible with at least one allowed starting vector and all $l$ resulting vectors of even sum. Its generating function is
$$
 \sum_{l\ge0}a_lt^l=
 \frac{1-t-4t^2+10t^3-4t^4-4t^5-48t^6+24t^7+96t^8}
 {(1-2t)^2(1+t)(1+2t)(1-4t+2t^2)} .
$$
Starting from the full set gives 172 reachable subsets, including the empty set. Each letter has a deterministic action on each subset. The denominator times the counts agrees with the numerator through degree 180 by the exact replay; the 172 consecutive zero coefficients in degrees 9 through 180 certify the identity by Cayley–Hamilton. The pole at $1/(2+\sqrt2)$ survives. Thus $a_l/4^l=O(\theta^l)$, $\theta=(2+\sqrt2)/4=0.85355339\ldots$. This is the sharp exponential scale for the word count permitting *some* orientation. A single forbidden word already gives an exponential bound sufficient for the limiting theorem.

### A finite-width sandwich

Let $M_j=2^j\Pr(\bigoplus F=2^{j-1})$, frozen at all larger widths for that single error. To retain this syndrome at width $H$ while satisfying the additional $A$ test, the upper direction word from $\max(3,j)$ through $H-2$ must be among the admissible words just counted. The final bit is omitted because its outgoing carries are not tested. The direction identity gives a bound $C\theta^{H-j}M_j$, with an absolute constant absorbing the endpoint shifts. In particular a fixed single-error mass subject to the $A$ test tends to zero exponentially, even though the unrestricted normalized mass is exactly constant. For the native target 16 the complete joint masses at widths 5 through 8 are $21/8,51/32,33/32,345/512$.

Since $L_H=\sum_{j\le H}M_j$, for every fixed $K$ one has
$$
           (1-C\theta^K)L_{H-K}\le U_H\le L_H\qquad(H\ge K+3).
$$
This proves the assertions about lower and upper limits by taking $H$ to infinity then $K$ to infinity. The unconditional interlacing bound removes a further $O(\sqrt H)$ even if all four output repairs are tested. Also $M_j=2E_{j-1}-E_j\le E_{j-1}$ because $E_j$ is nondecreasing. Consequently the excluded one-error mass is $O(E_H)$ by the geometric series. For zero output errors the corresponding direction-freezing argument fails: indeed the [common interlaced cylinders](CUBIC-RAW-OVERLAP.md) have positive normalized mass at every width.
