# Seventeen labels detect Dedekind RH in an A5 closure

The distinctions already observed for [S4](https://github.com/eliottcassidy2000/math/blob/d30adf2257a8ea2677d571b0184e49388ff3664d/research/dedekind_s4_sharp_prime_knot_registers.md) have a simple-group analogue. In an A5 closure, **17 positive labels suffice without any irreducible Artin holomorphy claim**. The same 17 labels cannot positively reconstruct the regular character using proper permutation characters, even allowing unobserved negative terms: that formal budget is 22. The missing step is supplied by an Aramata–Brauer transfer between two unramified-reader fields, not by extra prime labels.

Let X_H denote the permutation character of G/H. For each stabilizer write its multiplicities in the order (trivial, each of the conjugate degree-three characters, degree four, degree five). The two degree-three multiplicities agree because the character is rational. The exact table is:

    H order          60   12    10     6      5      4      3      2      1
    orbit size        1    5     6    10     12     15     20     30     60
    multiplicities  1000 1010 1001  1011   1101   1012   1121   1123   1345

The table follows by averaging the characters over each subgroup, or by the subgroup replay below. Denote the stabilizers of index 5, 6, 10, 12 by A4, D5, S3, C5 respectively; D5 has order 10. Directly,

    Reg_G = 3 X_C5 + 4 X_A4 + 2 X_D5 − 8·1.

(The [Bartel–Dokchitser paper](https://ems.press/journals/jems/articles/12387) provides the general Brauer relation setting.)

## Two observed fields, with the third transferred

Let L/Q have group A5, and observe E=L^C5 and F=L^A4. The sum of their fixed-point reads is 17 on the identity, 1 on a double transposition, 2 on a 3-cycle, and 2 on both classes of 5-cycles. These are determined by the splitting type in the natural quintic action. The positive product ζ_E ζ_F is covered by the [one-sided Frobenius transfer](https://github.com/eliottcassidy2000/math/blob/1c5986de470592950b8f70a978c6b52fd6e3d167/research/dedekind_rh_one_sided_frobenius_coloring_knots.md), with baseline 2P. Its lower prime-knot bound is equivalent to RH for both E and F.

Now C5 is normal of index two in D5. Thus E/L^D5 is Galois, and Aramata–Brauer makes ζ_E/ζ_(L^D5) entire. RH for E therefore gives RH for L^D5 even though its labels were not observed. The displayed relation gives

    ζ_L ζ_Q^8 = ζ_E^3 ζ_F^4 ζ_(L^D5)^2,

so ζ_L has no off-line zero if the observed fields satisfy RH. Conversely RH for ζ_L implies RH for both observed fields by Aramata–Brauer. This proves the equivalence without assuming Artin holomorphy. It leaves the actual one-sided bound open.

The cost 17 is sharp for reconstructions that must account for every irreducible using observed constituents, optionally via positive Aramata–Brauer field transfers: the first orbit that contains the degree-three pair has size 12 and lacks the degree-four constituent. Any orbit that adds the four costs at least five labels. The next individual orbit containing the degree-three pair costs at least 20. An Aramata–Brauer descendant cannot create new representation constituents: its permutation representation embeds in that for the observed extension. This is not a lower bound on arbitrary analytic methods.

## Direct positive regular-character reconstruction needs 22

Here positive terms in a signed expression for a positive multiple of Reg must be observed; negative terms are allowed to be arbitrary proper orbit characters. The linear functional m₅−m₃ is nonnegative on **every** proper orbit, but has value 2 on Reg. Therefore the positive side must contain an orbit with positive functional value. It also needs the degree-three pair and the degree four. Under cost 22 the only possible positive orbit carrying the degree-three pair is the degree-12 orbit or the degree-20 orbit. The latter has zero functional value and cannot add even a degree-five orbit below the threshold. The degree-12 orbit with another proper orbit must either add a degree-five-index orbit X_A4, which has zero functional value, or add X_D5 of index six, which has no degree-four constituent. Including both costs 23. The other options under cost 22, including an extra singleton or another degree-five-index orbit, cannot meet all conditions. At cost 22 the degree-12 and degree-10 orbits attain the bound:

    Reg_G = 3 X_C5 + 4 X_S3 − 2 X_D5 − 4·1.

This does not require the negative field to be observed: a zero of ζ_L implies a zero in the positive zeta product after multiplying by the two denominator zetas, which are holomorphic at off-line zeros.

## Exact subgroup/multiplicity replay

Only the summed degree-three character is needed, so all arithmetic is rational. The subgroup search starts at the trivial subgroup and adjoins one group element at a time; hence exhausts every subgroup. The paired character values (6,−2,0,1,1) are used only through their half multiplicity.

```js
const perm=a=>a.length===0?[[]]:a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));
const A=perm([0,1,2,3,4]).filter(a=>a.reduce((n,x,i)=>n+a.slice(i+1).filter(y=>y<x).length,0)%2===0),L=A.length;
const loc=new Map(A.map((x,i)=>[x.join(""),i])), m=A.map(a=>A.map(b=>loc.get(b.map(x=>a[x]).join(""))));
const bits=A.map((_,i)=>1n<<BigInt(i));
const type=A.map(a=>{let f=a.filter((x,i)=>x===i).length;return f===5?0:f===1?1:f===2?2:3});
const chars=[[1,1,1,1],[6,-2,0,1],[4,0,1,-1],[5,1,-1,0]];
function expand(H,g){let s=new Set(H),q=[...H];
 for(let i=0;i<q.length;i++)for(const a of H.concat(g)){
  const b=m[q[i]][a];if(!s.has(b)){s.add(b);q.push(b);}
 }
 return q.sort((a,b)=>a-b);
}
const queue=[[0]],seen=new Set(["0"]),types=new Map();
for(let i=0;i<queue.length;i++){
 const H=queue[i],v=chars.map((ch,j)=>H.reduce((s,k)=>s+ch[type[k]],0)/H.length/(j===1?2:1));
 if(v.some(x=>!Number.isInteger(x)||x<0))throw Error("multiplicity");
 const key=[60/H.length,...v].join(",");types.set(key,(types.get(key)||0)+1);
 for(let g=1;g<L;g++)if(!H.includes(g)){
  const J=expand(H,g),key=J.join(",");if(!seen.has(key)){seen.add(key);queue.push(J);}
 }
}
console.log({subgroups:queue.length,rows:[...types].sort((a,b)=>Number(a[0].split(",")[0])-Number(b[0].split(",")[0]))});

if(queue.length!==59||types.size!==9)throw Error("A5 subgroup census");
```
