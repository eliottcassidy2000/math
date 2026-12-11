# Sharp dyadic totient drift with three interacting Fermat switches

December 11, 2026. Let \(A(m)=|\varphi^{-1}(m)|\), and write \(m=2^kD\) with \(D\) odd. Assume
\[
                         v_3(D),v_5(D),v_{17}(D)\le1 .
\]
For every \(h\ge0\),
\[
 A(2^hm)\ge \lceil c(D) A(m)\rceil,\qquad
 c(D)=
 \begin{cases}
 8/9&257\mid D,\\
 16/17&257\nmid D,\ 65537\mid D,\\
 32/33&257\cdot65537\text{ is coprime to }D .
 \end{cases}                                                 \tag{1}
\]
All three constants are sharp, on actual towers. In particular these are uniform bounds over arbitrary odd factors of \(D\) in the displayed valuation domain, even when \(3,5,17\) all divide \(D\). This is not a general resolution of [Carmichael's conjecture](https://www.ford126.web.illinois.edu/wwwpapers/totients-era.pdf).

The [independent Fermat switches](cauchy_carmichael_fermat_switch_banks_20261210.md) alone leave early drops such as \(11\to10\) before the higher optional bits help. The new step is to sum the interacting carrier choices **before** comparing grades. The two-sided comparison is then sharper than either independent-switch or omitted-prefix bookkeeping.

## An exact grouping by set partitions

Use labels \(1,2,4\) for \(3,5,17\); \(E\subseteq\{1,2,4\}\) may be read as a bitmask. There is a carrier prime for each nonempty block, with odd predecessor part exactly the product of the block's Fermat labels:
\[
\begin{array}{c|rrrrrrr}
\text{block mask}&1&2&3&4&5&6&7\\\hline
\text{carrier}&7&11&31&137&103&1361&1021\\
v_2(\text{carrier}-1)&1&1&1&3&1&4&2 .
\end{array}
\]
Each prime is verified by trial division. First normalize odd preimages as in the independent-switch identity: delete \(3,5,17\) when to the first power, and replace their squares by the respective singleton carriers. A square and its own carrier cannot occur simultaneously under the valuation cap. Also delete any first power of \(257,65537\), leaving any higher power in place. Retain all other prime-power information.

In the normalized odd number, remove each carrier to exponent **exactly one**, while keeping carriers of exponent at least two in the base \(B\). Record the union \(E\) of the removed blocks. The blocks are necessarily pairwise disjoint, since any overlap would spend twice one of \(3,5,17\). Any retained carrier also has block disjoint from \(E\), for the same reason. It follows that the entire reverse fiber consists of **all set partitions** \(\pi\) of \(E\), reinserting the indicated exponent-one carriers. No partition clashes with the retained base. All use the same odd part of the totient. They are disjoint options and normalize to the same \((B,E)\). Carrying any removed information only through the set \(E\), rather than the initial factorization, is what allows remerging \(7\cdot11\) into \(31\) and the other analogous moves.

Now reverse the singleton Fermat switches. For a labeled Fermat prime with weight \(w=1,2,4\), it can be omitted or inserted at its weight. If \(\pi\) uses the corresponding singleton carrier, that copy can instead be replaced by the square of the Fermat prime, giving the extra relative weight \(w-u\), where \(u=1,1,3\) is the carrier's grade. Thus the exact contribution by odd grade, relative to the grade of \(B\), is a polynomial
\[
 B_{E,H}(z)=
   \prod_{v\in H}(1+z^v)
   \sum_{\pi\ \mathrm{partition\ of}\ E}
     z^{\sum_{S\in\pi}u_S}
       \prod_{i=0}^{2}\left(1+z^{2^i}
             +\mathbf1_{\{\{2^i\}\in\pi\}}z^{2^i-u_{\{2^i\}}}\right).
\]
In this formula a singleton \(\{2^i\}\) means its one-bit block, and \(H\subseteq\{8,16\}\) records which of \(257,65537\) are absent from the remaining base and thus optional. The higher Fermat primes never occur among the seven carrier labels, so this last factor is independent of the partition. Conversely every coefficient here counts distinct literal odd integers, by uniqueness of both normalization steps.

For a polynomial with coefficients \(b_i\), the full totient multiplicity contribution at a relative grade \(t\) is \(F(t)=\sum_{i\le t}b_i+b_t\), with out-of-range coefficients zero. The extra \(b_t\) counts the distinction between the odd input and its double at exact grade. It is constant after the support. The minimum ratios over positive \(F(t)\) and \(t'<t\) read in the forward order \(F(t)/F(t')\) (requiring \(F(t')>0\)) are as follows. Negative grades have zero contribution and do not worsen a bound.

| \(E\) | Neither high bit | 8 only | 16 only | Both |
|---|---:|---:|---:|---:|
| 0 | 8/9 | 16/17 | 8/9 | 32/33 |
| 1 | 12/13 | 24/25 | 12/13 | 48/49 |
| 2 | 12/13 | 24/25 | 12/13 | 48/49 |
| 3 | 26/29 | 52/55 | 26/29 | 104/107 |
| 4 | 12/13 | 24/25 | 12/13 | 48/49 |
| 5 | 12/13 | 25/26 | 12/13 | 51/52 |
| 6 | 13/14 | 26/27 | 13/14 | 52/53 |
| 7 | 71/75 | 71/73 | 71/75 | 71/72 |

Each group obeys its ratio independently. If a higher Fermat prime does not divide \(D\), its square cannot appear in a preimage or a normalized base, so its weight is guaranteed optional. Taking the appropriate column minima and summing the positive comparisons proves (1); classes that have not yet started only help later. This generalizes the [previous omitted-prefix drift bound](carmichael_fermat_prefix_uniform_dyadic_drift_20261211.md) on this capped-valuation domain without asserting its hypotheses at higher odd valuations.

## Sharp examples and exact check

For \(D=257\), the unique normalized base at grades through 16 is \(257^2\); for \(D=65537\), the analogous statement through grade 32 holds with \(65537^2\). Indeed for a prime odd part \(f\), an odd preimage must obtain that one prime either from \(f^2\) or from a single prime \(1+2^u f\), with all remaining factors optional first powers of Fermat primes. In these ranges all the latter candidate carriers are composite, certified for successive \(u\ge1\) by the following divisors:
\[
\begin{array}{c|l}
 f&\text{proper factors of }1+2^u f\\ \hline
257&5,3,11,3,5,3,67,3,5,3,7,3,5,3,1123,3\\
65537&5,3,17,3,5,3,7,3,5,3,17,3,5,3,23,3,
        5,3,7,3,5,3,29,3,5,3,17,3,5,3,7,3.
\end{array}
\]
The first tower therefore goes from 9 to 8 between grades 15 and 16; the second from 17 to 16 between grades 31 and 32. For \(D=1\) the pure-Fermat tower goes from 33 to 32 over grades 31 to 32, since \(2^{32}+1=641\cdot6700417\). The usual elementary fact that a prime \(1+2^u\) has \(u\) a power of two makes these rosters complete.

The table can be replayed using only integer operations:
~~~js
const cost=[0,1,1,1,3,1,4,2];
function parts(E){
 if(!E)return [[]];const out=[],lo=E&-E;
 for(let s=E;s;s=(s-1)&E)if(s&lo)for(const p of parts(E^s))out.push([s,...p]);
 return out;
}
function mul(a,b){
 const c=Array(a.length+b.length-1).fill(0);
 a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;
}
function bit(w,u){
 const a=Array(w+1).fill(0);a[0]=a[w]=1;if(u!==undefined)a[w-u]++;return a;
}
for(let E=0;E<8;E++){
 let p=Array(14).fill(0);
 for(const P of parts(E)){
  let b=[1];for(let i=0;i<3;i++){let s=1<<i;b=mul(b,bit(s,P.includes(s)?cost[s]:undefined));}
  const g=P.reduce((q,s)=>q+cost[s],0);b.forEach((v,i)=>p[g+i]+=v);
 }
 const out=[];
 for(let H=0;H<4;H++){
  let b=p;for(let i=0;i<2;i++)if(H>>i&1)b=mul(b,bit(8<<i));
  let sum=0;const f=b.map(v=>(sum+=v)+v);f.push(sum);
  let a=1,d=1;
  for(let i=0;i<f.length;i++)for(let j=i+1;j<f.length;j++)
    if(f[j]*d<a*f[i]){a=f[j];d=f[i];}
  out.push([a,d]);
 }
 console.log(E,out);
}
~~~

The grouping differs from the [connected exchange expansion](riemann_carmichael_connected_exchange_gas_20261210.md): this is an explicit finite roster with interacting carriers whose whole fibers can be summed exactly, rather than a claim that arbitrary exchanges split. It also illustrates the phenomenon in the [joint maximal bound](riemann_erdos25_joint_activated_bundle_maximal_20261211.md) that comparing already aggregated objects can be stricter than separately comparing contributions.
