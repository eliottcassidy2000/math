# Which two tournament arcs select all four classes?

In the labeled four-vertex tournament cube, a two-dimensional face consists of independently flipping two named arcs, leaving four arcs fixed. It sees all four ordinary isomorphism classes **if and only if** the two names are disjoint and the fixed 2-by-2 crossing board between the two pairs has odd orientation parity (relative to one uniform direction between pairs). Consequently exactly 24 of the 240 square faces are full selectors: eight for each of three ways of splitting into pairs.

**Adjacent named arcs are impossible.** Write x for their shared vertex. The other triple is fixed. If that triple is cyclic there is no transitive corner. Otherwise order it u→v→w, with u→w. To produce a source attached to a cycle, the source has to be u, because x being source would leave the fixed triple transitive; on the remaining triple the arrows must give x→v→w→x. Thus x's outgoing mask to u,v,w is (0,1,0). To produce a sink attached to a cycle, analogously the mask must be (1,0,1). These differ in all three positions, but only two are variable.

**Disjoint names.** If the crossing board is constant, both pairs are ordered uniformly and every corner is transitive. If it has two reversals in the same row or column, there are two vertices of one pair with identical cross-neighborhoods, so swapping them identifies the two settings of that internal edge. If the two reversals are diagonal, every vertex has exactly one cross win, and after either internal setting all scores are 1 or 2: only the strong class occurs. With odd parity, swapping endpoints of each pair and taking full converse reduces to one exceptional crossing. For example fix 2→0 and all other crosses from {0,1} to {2,3}; the named arcs are 01 and 23. Starting with the two forward choices, the four corners (none, first, second, both) are the sink+cycle, transitive, strong, and source+cycle classes. This also shows that, up to an offset from the fixed board, **self-converse versus not is the XOR of the two orientation bits**. The two full classes within either coarse value are not interchangeable.

## A toothpick family, with the contact marks carried along

Use the [classical geometric toothpick archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_joint_parity_20261102/toothpick.md) and [Applegate–Pol–Sloane](https://arxiv.org/abs/1004.3036). Each newborn stick has one birth parent. Give each stick two **tagged formal endpoints**, and make their internal direction the stick's bit. On every parent–child contact put a fixed odd crossing board, choosing an order of the two sticks; noncontact cross-arcs can be arbitrary. This constructs one tournament on all tagged endpoints at every finite stage and is compatible under induction: existing boards never change. It neither identifies touching physical points nor asserts a tournament-count recurrence for the classical toothpick set.

Observe only the induced four-vertex class of each parent–child contact. After decoding the fixed crossing chart, a report gives both endpoint bits. Thus the complete report is realizable iff all reports touching any one stick agree on its bit. On any finite connected contact graph with at least one edge this gives 2^n full reports on n sticks. Keep instead the *self-converse bit* of each report, subtracting the chart's fixed offset. Then the reports are the edge XORs of the stick bits. They are realizable iff every cycle has zero total XOR, and they forget exactly a simultaneous complement on each component. On the classical birth tree every binary edge word is allowed, with just two global lifts. A marked seed bit repairs the loss without caring how large the stage is.

This gives a concrete counterpart to the shore-versus-partner distinction: observe a transported bit on one stick and put an independent fair mask on its neighboring stick. The four-class chart retains the transported bit exactly; the self-converse bit is uniform regardless of its bias. It hides even an alternating signal, not merely a small signal. Conversely, if the neighboring stick direction is marked, the one coarse bit suffices. An endpoint transposition moves the unique exceptional cross to another location, changing precisely two cross arcs; this is a local relabeling cost, not a claim about global Chan–Pak bounds.

```js
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const ty=m=>{let d=[0,0,0,0];edges.forEach(([a,b],i)=>d[(m>>i)&1?b:a]++);return d.sort().join("");};
const by={};let masks=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let m=0;m<64;m++)if(!(m&((1<<a)|(1<<b)))){
 const f=[m,m^(1<<a),m^(1<<b),m^((1<<a)|(1<<b))].map(ty);if(new Set(f).size===4){let key=edges[a].some(x=>edges[b].includes(x))?"adj":"disjoint";(by[key]??=[]).push([a,b,m,f]);}}
for(let lead=0;lead<8;lead++)for(let in02=0;in02<2;in02++){
 let m=(lead&1)|((lead&2)<<2)|((lead&4)<<3)|(in02<<1);
 masks.push([lead,in02,[0,4,16,20].map(j=>ty(m^j))]);}

if(Object.keys(by).join()!=="disjoint"||by.disjoint.length!==24)throw Error("selector count");
for(const [a,b,m] of by.disjoint){
 let cross=edges.map((e,k)=>k===a||k===b?0:((m>>k)&1)^(e[0]===edges[b][0]||e[0]===edges[b][1]?1:0));
 if(cross.reduce((r,s)=>r^s)!==1)throw Error("cross parity");
}
console.log("240 square faces checked, 24 full selectors.");
```

## Exact ±100 on a fixed Legendre frame containing 19 and 163

The [archived Heegner selector](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_heegner_selector_20261122/HEEGNER.md) keeps a prescribed quadratic-residue frame and measures Hamilton paths, the observable in the Chan–Pak problem. Here the two Heegner primes are the fixed exceptional cross: 163→19, since 163≡11≡7² mod 19. Use the labeled slot order (19,a,163,b) with a∈{71,43}, b∈{211,227}. With the convention q→p iff q is a square mod p, the only changes across the four boards are the internal 19–a and 163–b arcs. The four Hamilton counts in row-major choice order are (3,5;1,3), exactly those of the four classes.

Adjoin the fixed ordinal sum of the directed quadruples (991,1931,8419,3727) and (9059,44867,209299,196687) after the chart. Every listed prime is 3 mod 4. In each quadruple the forward orientation except for the long return gives five Hamilton paths; all arrows between the three blocks go forward, so the total Hamilton count multiplies by 25. The new four values are **(75,125;25,75)**. In particular the two disjoint named reversals take **25↔125**, an exact signed ±100 while the 19–163 edge and the eight-prime multiplier are held fixed in their slots. This certifies a local structured move, not a universal Hamilton-count theorem. The change is a replacement of the two prime representatives as well as a two-bit change of the labeled slot tournament.

The occurrence of 163 in CM approximations to π and the archived value j(τ)=−640320³ are separate arithmetic facts; nothing in this 12-vertex construction estimates π. What transfers from the Heegner archive is the Legendre contact convention and retention of named edges, not an equality between a Hamilton count and a Fourier coefficient.

```js
const M=3000000, sieve=new Uint8Array(M+1);
for(let p=2;p*p<=M;p++)if(!sieve[p])for(let q=p*p;q<=M;q+=p)sieve[q]=1;
const P=[];for(let p=3;p<=M;p+=4)if(!sieve[p])P.push(p);
function power(x,k,p){x%=p;let a=1;while(k){if(k&1)a=a*x%p;x=x*x%p;k>>=1;}return a;}
const wins=(x,y)=>power(x,(y-1)/2,y)===1;
const banned=new Set([19,163]);const pick=f=>{const p=P.find(q=>!banned.has(q)&&f(q));if(!p)throw Error("prime limit");banned.add(p);return p;};
const a=[0,1].map(i=>pick(p=>wins(p,163)&&wins(19,p)===(i===0)));
const b=[0,1].map(j=>pick(p=>[19,...a].every(q=>wins(q,p))&&wins(163,p)===(j===0)));
const strong=[[0,1],[1,2],[2,3],[3,0],[0,2],[1,3]], cols=[];
for(let k=0;k<8;k++)cols.push(pick(p=>[19,163,...a,...b].every(q=>wins(q,p))&&cols.every((q,j)=>wins(q,p)===(j<4&&k>=4||strong.some(([x,y])=>x===j%4&&y===k%4)))));
function H(V){const n=V.length,z=new Float64Array((1<<n)*n);for(let j=0;j<n;j++)z[(1<<j)*n+j]=1;
 const A=V.map(x=>V.map(y=>x!==y&&wins(x,y)));for(let m=1;m<1<<n;m++)for(let j=0;j<n;j++)if(z[m*n+j])for(let k=0;k<n;k++)if(!(m>>k&1)&&A[j][k])z[(m|1<<k)*n+k]+=z[m*n+j];return z.slice(-n).reduce((a,b)=>a+b,0);}
console.log({a,b,cols,h:a.map(u=>b.map(v=>H([19,u,163,v,...cols])))});

```

## Keep only Hamilton counts: a graph-gradient error-correcting code

Order every contact (u,v) and always use the same canonical crossing selector, whose forward-forward count is 3 and whose first-only flip gives 1. The four Hamilton values are equivalently

    C_(u,v) = 3 + 2(x_v−x_u).

Thus a count 3 forgets which equal pair occurred. On a connected graph a single noncentral contact fixes two unequal endpoint bits, and integrating the other edge differences then restores every bit. The only global ambiguity of the whole noiseless count bank is the two constant assignments, both giving all 3s. To test an arbitrary proposed count report, subtract 3, divide by 2, check the usual zero signed sum on every cycle, then integrate: the resulting vertex potentials must have range at most 1. These two conditions are sufficient because an integral potential of range at most 1 can be translated into {0,1}. No prime orientation is needed for this abstract contact construction.

For a nontrivial connected carrier G the exact Hamming distance among distinct count reports is the **edge connectivity** λ(G). For two assignments x,y let d=x−y, a function with values in {−1,0,1}. The reports differ exactly on edges joining different values of d. If the possible reports differ, d is not constant, so some nontrivial level-set cut is included in their difference support. Conversely choose x to be the indicator of one shore of a minimum cut and y identically zero. Their reported difference is supported on exactly that cut. Hence on a toothpick birth tree the gradient code has distance 1, while using a Petersen contact graph gives distance 3 (one arbitrary bad contact correctable); using the complete graph on m sticks gives distance m−1. These are contacts between tagged sticks, not additional physical toothpick births.

A signed aggregate with edge weights w keeps still less:
    
    ∑_(u,v) w_(u,v)(C_(u,v)−3) = 2∑_v (signed divergence of w at v) x_v,

where divergence uses incoming minus outgoing weights. Every circulation of weights is invisible to this aggregate, even though the separate labeled reports detect its individual contact variations. This is an exact graph comparison for the difference between preserving each named mark and preserving a sum.
