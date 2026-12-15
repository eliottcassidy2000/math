# The penultimate Gilbreath rail has an exact one-cell Gray mark

[Cauchy's three-rail theorem](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md) locates the eligible moves in the pinned-wall band. [Ramanujan's first-charge gate](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md) rules out moves that exceed the defect budget; [Euclid's first-move residue test](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/gilbreath_first_penultimate_rail_charge_and_mod8_screen_20261215.md) can read stages one by one. The entire penultimate branch history can instead be recovered from one end mark, and its lowest few bits reveal genuinely early moves even if later moves are unknown.

## The mark and its partial version

Use the notation v_j of the three-rail theorem for the penultimate half-defect. In the c=1 cases it starts at v₁=1. Column 2 cannot change it: reflection about U=2 maps 1 to 1, so no positive charge is recorded. For j≥3,
```
v_j = v_(j−1)  or  2^(j−1)−v_(j−1).
```
The second choice is a positive subtraction. Let e_j=1 for that choice and define z_j=(v_j−1)/2. Then z₂=0 and z_j is either z_(j−1) or 2^(j−2)−1−z_(j−1). In the latter case the new top bit is one and all previous bits are complemented. Thus, if the rail is read at column J,
```
Σ_(j=3..J) e_j 2^(j−3) = z_J XOR (z_J >> 1).
```
Indeed each ordinary bit of z_J is the XOR of its introduction bit and every later introduction bit. This makes v_J=1 an exact certificate of no positive penultimate moves. It also pins the local rail history among all possible sign choices without claiming that each history can attain a specified **joint** two-parent defect. This is a different use of Gray structure from the [all-row silent Gray codebook](https://github.com/eliottcassidy2000/math/blob/f8a89e323b5d5f208771d0967029c59a2a877ea2/abstract-concepts/pascal-mask-takagi-slope-and-five-color-widths.md): here the named rail mark decodes, rather than hides, the signs.

More usefully, for 1≤m<J−2 a single read of **v_J mod 2^(m+1)** gives z_J mod 2^m, hence all signs e₃,…,e_(m+1) and the *parity* of the remaining signs. The earliest genuine move, e₃, is read from v_J mod 8 no matter how many later moves occur. Mod 4 only gives parity of the full move count. Since the marked cell's half-height is 2^(J−1)−v_J, this is equally one read of its half-height to those precisions. In the k=11,E=20 published witness, the only positive penultimate move at column 3 gives v_J=3. This does not extract mod-8 heights from Rule 90: the needed numerical residue is an additional observable.

## A different cheap veto from actual half-gaps

Write H_(r,j) for the r-fold height at column j of the odd-prime half-gap tape (original gap divided by two). In the penultimate rail of the pinned-wall model ending at depth-plus-column P, a move at (P−j,j) requires its left parent H_(P−j,j−1) to be **maximal**, namely 2^(j−2). This requirement can be tested on the actual half-gaps without generating that whole cone. If the maximum on the parent's ancestral interval in any already computed forward row d≤P−j is smaller, the parent cannot be maximal. For d<P−j, the *range* (max minus min) in that row suffices instead of the maximum: the next fold is bounded by that range, and subsequent maxima cannot increase. The tested intervals at a common forward row are nested as j increases, ending at P−1−d. Thus once the range or maximum test vetoes a level, it also vetoes every larger eligible level to which that same forward row applies. A rolling range table or a scan of the specified interval suffices. This addresses the near-maximal model requirement, not the legal orientation of arbitrary actual gates.

In the first 262,144 odd-prime half-gaps (ending at 3,681,151), the least folded depths at which the entire remaining row has maximum below the necessary left-parent height are:

| Rail level j | Required half-height | First global veto depth d |
|---:|---:|---:|
| 3 | 2 | 112 |
| 4 | 4 | 109 |
| 5 | 8 | 97 |
| 6 | 16 | 80 |
| 7 | 32 | 48 |
| 8 | 64 | 6 |
| 9 or larger | 128 or larger | 0 |

This veto is valid whenever the relevant parent is at or beyond that forward depth and its ancestral interval is inside the scanned region. The calculation never uses the prime-2 boundary and reproduces [Fermat's depth-112 cooling](https://github.com/eliottcassidy2000/math/blob/613422b0da6cf534588f9eda87ad2e5a11d3abd1/research/gilbreath_two_edge_five_color_sequence_and_wide_band_density.md). It complements [Weil's actual orientation prefix test](https://github.com/eliottcassidy2000/math/blob/f5a7cc9e30b65cbe12509255fdfe1c44d8728c34/research/weil_gilbreath_actual_penultimate_rail_prefix_budget.md) and [Cauchy's local gcd/parity veto](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md). No conclusion on the next unproved wall or arbitrary future prefixes follows.

Replay checks 524,286 histories, 8,388,612 partial marks and the actual finite cooling profile.
```js
let checks=0,marks=0;
for(let J=3;J<=20;J++)for(let m=0;m<2**(J-2);m++){
 let v=1;for(let j=3;j<=J;j++)if((m>>(j-3))&1)v=2**(j-1)-v;
 const z=(v-1)/2;
 if((z^(z>>1))!==m)throw Error("Gray reversal");checks++;
 for(let a=1;a<J-2;a++){
  const residue=v%(2**(a+1)), q=(residue-1)/2;
  const low=(1<<(a-1))-1;
  let tail=0;for(let h=a-1;h<J-2;h++)tail^=(m>>h)&1;
  if(((q^(q>>1))&low)!==(m&low)||((q>>(a-1))&1)!==tail)throw Error("partial mark");
  marks++;
 }
}
const N=262144,S=new Uint8Array(4400000),P=[];
for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){
 P.push(p);for(let q=p*p;q<S.length;q+=p)S[q]=1;
}
if(P.length!==N+2)throw Error("size");
const row=Int32Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const bounds=[1,2,3,4,7,8,15,16,31,32,63,64], first=new Map(), sample=[];
let n=N;
for(let d=0;d<=200;d++){
 let cap=0;for(let i=0;i<n;i++)cap=Math.max(cap,row[i]);
 for(const b of bounds)if(cap<=b&&!first.has(b))first.set(b,d);
 if([0,1,2,4,8,16,24,32,48,64,96,112].includes(d))sample.push([d,cap]);
 if(cap<=1){if(d!==112)throw Error("unexpected endpoint");break;}
 for(let i=0;i<n-1;i++)row[i]=Math.abs(row[i+1]-row[i]);n--;
}
console.log({checks,marks,last:P.at(-1),first:[...first],sample});
```
