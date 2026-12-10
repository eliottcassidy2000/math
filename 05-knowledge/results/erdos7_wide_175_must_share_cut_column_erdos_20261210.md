# Erdős #7: if 175 is wide it must share the cut column

**PROVED, restricted.** In the [remaining two-25 chart](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md), the 245 restriction lies in the wide row of column 0, where the 49 cut also lies. If 175 is in the wide row, it must lie in that same column. This leaves nine normalized placements of 175, not ten. In the sole remaining wide placement, the next two smooth labels 875 and 1225 must together cover at least ten early atoms. The narrow placements and the separate double-35 charts are not excluded.

## Two replays with the same correction

For wide 175, write \(c=0,1\) for its column. Use the preceding digit order \(u,c,h,d,r\) (the \(c\) in the order denotes the column coordinate). The scalar bound and clipped state replay are unchanged; just extend the clipped bank from 83 to 397. The exact data are
\[
\begin{array}{c|c|r|r}
c&\text{surviving atoms }H&10^{24}t&10^{24}s\\\hline
0&518&999343206236378259948165&4943814994136021039467\\
1&508&995053217859577529474955&4943814994136021039467
\end{array}
\]
where \(Ht/6125-s\) is the absolute late upper bound. The equal saving numerators are a replay outcome, not a claim that the two bank measures are equal. The smooth lower bound is
\[
 L(H)=H/6125-27/(49\cdot500)-34/(125\cdot294)-(1/24-1/35)+1/175+1/245.
\]
For \(c=1\), \(L(H)-(Ht/6125-s)>27/10^6\). For \(c=0\), define \(\varepsilon=Ht/6125-s-L(H)\). Exact arithmetic gives \(2<6125\varepsilon<201/100\).

In the \(c=0\) chart let \(K\) be the union mass of 875 and 1225 on the early grid after removing 175 and 245. The smooth allowance bills each of these at its full absolute mass. Replacing those bills by the actual union makes a cover require
\[
 6125 K \ge 6125(1/875+1/1225-\varepsilon)>9.
\]
Both cuts are unions of whole \(1/6125\) atoms, since their moduli divide 6125. Thus their union has at least ten atoms. The same argument substituting one bill at a time requires at least five atoms from 875 and at least three from 1225 individually. These are necessary appearances on the grid, not yet a contradiction.

## Exact replay

Use the Node block in the [preceding note](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md) through the end of its definition of `margin`. Run it with the line defining `s` in `margin` changed from prime cutoff 83 to 397, and replace the rest of the block by the following two tests. They use the same independently computed upper scalar and lower bank rounding.

~~~js
const openWide = [
  "45,54,9,135,120,20,80,24,4,20,6,1;0,0,0,55,96,16,0,0,0,0,0,0;0,0,0,60,0,0,60,0,0,15,0,0",
  "45,54,9,135,110,20,80,24,4,20,6,1;0,0,0,55,86,16,0,0,0,0,0,0;0,0,0,60,0,0,60,0,0,15,0,0"
];
for(const col of [0,1]) {
 const x=live.find(o=>o.A.join(",")==="0,4,"+col&&o.B.join(",")==="0,0,1");
 if(!x || !x.K.some(([k])=>k===openWide[col])) throw Error("shape");
}
const [a,b]=margin(openWide[1]);
if(a*1000000n<=27n*b) throw Error("untouched double column");
const [c,d]=margin(openWide[0]), e=-6125n*c;
if(e<=2n*d || 100n*e>=201n*d) throw Error("next mixed union");
~~~
