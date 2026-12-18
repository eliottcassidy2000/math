# A strict unit-apex three-moment collision at every width at least seven

Combine [Riemann's strict width-seven seed](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) with the [positive-right-padding lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/32df17cf659cc5a57bd490174101627da976175e/abstract-concepts/gilbreath-three-moment-collision-all-widths.md). The new strengthening is that every width w≥7 admits **all three requirements simultaneously**: wholly strict common signs, exactly three common offset moments, and one apex exactly **1**. The paired templates can match any fixed finite odd wheel pointwise and remain jointly admissible. This is an integer-template theorem, not a claim of actual prime windows.

## Strict seed and the nonvanishing padding polynomial

Use the linked width-seven offsets, but replace their final +1 by a∈{1,2}; take M≥3. The seed proof applies since 0<a/M≤1. It gives apices a and 484M+a. The difference of right-edge vectors, second minus first and divided by M, is

    D = (0,42,−216,1012,268,730,484).

It is independent of a. For example the two right edges at a=1 are obtained from

    (515,2047,251,967,217,70,0)M + (a,−a,−a,a,a,−a,a)
    (515,2089,35,1979,485,800,484)M + (a,−a,−a,a,a,−a,a).

A common appended gap L greater than both right-edge sums makes all new comparisons positive. The right-edge difference becomes its negated strict prefix sums, with a zero prepended. For w≥8 take r=w−8 such appends before the final one. The difference of the two right-edge sums at this point, up to sign and M, is exactly

    F(r)=Σ_(i=0)^6 D_i binom(r+6−i,6−i).

This counts the increasing chains in r strict prefix-sum operations followed by the terminal sum. There is no cancellation: the three terms with coefficients 42, −216, 1012 add to

    binom(r+3,3) (21r²−351r+8380)/10,

which is positive for every real r≥0 by its negative discriminant and positive leading coefficient. The remaining terms are positive at r≥0. Choose the final shared gap to equal **the larger right-edge sum plus one**. All new comparisons stay strict and positive. The new apices are now exactly 1 and 1+MF(r), with the roles alternating under the prefix map. Width seven uses the original a=1 seed. Every appended offset is common, so each of the first three moments is preserved; first gap, last gap and span are pinned between the tables.

## Keeping the unit clamp admissible

Choose M divisible by every named odd modulus and by every odd prime ≤2(w+1). All r preliminary padding gaps can be chosen as multiples of M above their required bound. Thus all offsets before the last clamp lie in the two residue types 0,a modulo every odd divisor of M. The final clamp may add a third residue, harmless at odd primes ≥5. At prime 3 it needs a separate choice: modulo 3 the right-edge vector before the clamp is a times a fixed vector independent of the chosen large padding gaps. This is true at the seed and is preserved because every preliminary gap is zero mod 3. The final endpoint is therefore 1+κ a mod 3 for a fixed κ depending only on the width. For κ=0,1,2 choose a=1,2,1 respectively: the final endpoint is then 1,0,0, always one of 0,a. This keeps the unit apex without sacrificing admissibility at the small prime.

For odd-prime sites double the half-offsets; the parity wheel is then safe. Put the two lists in disjoint spans whose starts differ by a multiple of M, so the named residues agree by position. If their combined marked sites are considered, primes >2(w+1) cannot have all residues occupied; the small primes were handled above. CRT guards at each unmarked site, followed by Dickson's conjecture on the joint admissible marked forms, would make the two runs consecutive. This is conditional, and the construction gives no bounded-gap or prime-2 wall claim.

## Integer replay over widths 7–90

~~~js
const U=[0,549,732,1966,2154,2920,5482,5997],V=[0,549,748,1818,2328,2878,5482,5997];
function calc(X){let G=X.slice(1).map((v,i)=>v-X[i]),T=[],S=[];while(G.length){T.push(G.at(-1));const d=G.slice(1).map((v,i)=>v-G[i]);S.push(d.map(v=>v===0n?0:v>0n?1:-1).join(","));G=d.map(v=>v<0n?-v:v);}return [T,S.join("/")];}
const sum=v=>v.reduce((a,b)=>a+b,0n);
function run(w,M,a){const X=[U,V].map(B=>B.map((b,i)=>BigInt(b)*M+(i===7?a:0n)));let T=X.map(B=>calc(B)[0]);for(let j=0;j<w-7;j++){let [s,t]=T.map(sum),L=(s>t?s:t)+1n;if(j<w-8)L=(L/M+1n)*M;X.forEach(B=>B.push(B.at(-1)+L));T=T.map(B=>{let y=L;return [L,...B.map(x=>(y-=x))];});}
return X;}
const checks=[];for(let w=7;w<=90;w++){const M=105n;let good=false;for(const a of [1n,2n]){const [X,Y]=run(w,M,a),[T,s]=calc(X),[Q,t]=calc(Y);if(s!==t||s.includes(",0")||T.at(-1)===Q.at(-1))throw Error("tape");
if(T.at(-1)!==1n&&Q.at(-1)!==1n)continue;
for(let k=1;k<=3;k++)if(sum(X.map(z=>z**BigInt(k)))!==sum(Y.map(z=>z**BigInt(k))))throw Error("moment");
if(new Set(X.map(z=>Number(z%3n))).size<3){checks.push([w,Number(a)]);good=true;break;}}
if(!good)throw Error("prime 3 "+w);}

if(checks.length!==84)throw Error(checks);
~~~
