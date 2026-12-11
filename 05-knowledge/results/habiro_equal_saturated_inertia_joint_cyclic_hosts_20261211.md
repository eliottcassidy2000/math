# Equal saturated inertia makes the joint cyclic Habiro cost free

**Proved for the joint finite regular host problem with cyclic local restrictions imposed.** Fix an odd \(p\). For each place \(i\), let \(b_i=v_p(r_i-1)\ge1\) and let its tame input have positive inertia and residue depths \(s_i,D_i\), and unit carry \(\kappa_i\). Put \(f_i=s_i+D_i\), and assume the saturated inertia depth \(h=b_i+f_i\) is the same at all places. Then the exact joint minimum on the cyclic restriction route is
\[
                              p^{h+\max_i f_i}.
\]
This is just the largest individual cyclic-route cost. In particular it needs neither equal residue depths nor equal residue primes. The statement does not compare this joint minimum against a host allowed to use rank-two restrictions at some places.

## Construction with an explicit action-coordinate match

Use the [cyclic restriction classification](fermat_habiro_cyclic_exception_to_frattini_20261211.md). It forces inertia order \(p^h\) and residue order \(p^{f_i}\) for every cyclic detector at place \(i\); taking zero carry in the host presentation is allowed. Hence an individual local image has order \(p^{h+f_i}\). Choose a place \(*\) with maximal \(f_i=F\) and take the split group
\[
     P=\langle a,t:\ a^{p^h}=t^{p^F}=1,\ tat^{-1}=a^{r_*}\rangle.
\]
The subgroup of principal units modulo \(p^h\) is cyclic for odd \(p\). The action \(r_*\) has order \(p^F\) because \(v_p(r_*-1)=h-F\). For every \(i\), the class \(r_i\) has order \(p^{f_i}\) and hence generates the unique subgroup of that order inside \(\langle r_*\rangle\). Choose a unit \(u_i\bmod p^{f_i}\) with \(r_i\equiv r_*^{p^{F-f_i}u_i}\pmod{p^h}\). The assignments
\[
             \tau_i\mapsto a,\qquad
             \sigma_i\mapsto t^{p^{F-f_i}u_i}
\]
then give the **marked** tame map at that place. Its image is exactly a split group of order \(p^{h+f_i}\), and the original local carry \(\kappa_i\) remains the unit in the image of \(\tau_i^{\kappa_i}\sigma_i^{p^{D_i}}\). The cyclic classifier therefore detects at each place. Conversely any joint host must contain the local image of the maximal place, of order \(p^{h+F}\), proving optimality in the stipulated finite host problem. No identification of the marked Frobenius generators across the places is required. The usual globalization and Habiro comparison are separate from the finite order argument.

## Two different depths at \(p=3\)

Take \(r_1=7\), \((s_1,D_1)=(1,2)\), and \(r_2=19\), \((s_2,D_2)=(1,1)\), with both input carries equal to 1. The saturated depth is \(h=4\), with residue depths 3 and 2. The shared host is \(C_{81}\rtimes_7 C_{27}\) of order 2187, using \(t\) at 7 and \(t^3\) at 19, since \(7^3\equiv19\bmod81\). The individual cyclic-route costs are 2187 and 729. The restricted inertia generator \(a^3\) has order 27 at both places; the candidate restricted Frobenius is \(a t^9\) at both, whose cube is \(a^{1+7^9+7^{18}}\) of exact order 27. Thus both restricted images really are cyclic and inertia-saturated, with different ambient residue depths. This is the counterpart to the mixed-carry penalties: aligned inertia makes the two actions sit in one cyclic chain.
