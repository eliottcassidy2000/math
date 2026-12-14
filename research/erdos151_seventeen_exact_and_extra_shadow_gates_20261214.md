# Seventeen support parents: exact maximum 41, with two new shadow gates

A triangle-free, K_(2,3)-free graph on seventeen vertices has at most **41 edges**, attained by Clebsch plus a leaf. [Euler's reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/c46bb7d7f505592d33474d80a0acc763c76f7d6c/abstract-concepts/open-wedge-constraint-matching/seventeen-parent-support-ceiling.md) excludes maximum degree at least six at 42 edges. Lower maximum degree can reach 42 only with sixteen degree-five vertices and one degree-four vertex. This note excludes that sequence. The ordinary Erdős #151 conjecture remains open.

## Finish the degree-five case

Choose a degree-five root v not adjacent to the degree-four site. The five independent neighbors of v meet the eleven outside sites in 20 incidences. Each outside site has at most two labels, or it has three common neighbors with v. Its two labels cannot occur at another site with two labels, or that pair has three common neighbors including v. Thus there are ten full sites and one empty site, or nine full sites and two singleton sites. The graph on full sites is a subgraph of Petersen, since two adjacent sites must have disjoint label pairs.

**One empty site.** All ten Petersen labels occur. Let R be the four or five neighbors of the empty site. The missing Petersen edges have both endpoints in R, except at most one edge to the unique degree-four vertex if it is outside R. Indeed every full site requires three internal neighbors after paying its two label contacts, except that the degree-four site requires two. Every Petersen edge internal to R must be missing to avoid a triangle through the empty site.

If no missing edge leaves R, the induced Petersen graph on R has maximum degree one except for at most one degree-two vertex. Choose two vertices in distinct components (|R|≥4); their unique Petersen common neighbor is outside R and remains adjacent to both. Together with their shared label and the empty site this gives three common neighbors. If one missing edge leaves R at r, there are five sites in R and the induced Petersen graph is a matching. Choose two vertices in different components of R−{r}; neither of their edges to the outside common neighbor was deleted. The same contradiction applies.

**Two singleton sites.** Relabel the missing pair to 01. Enumerate singleton marks, their possible mutual edge and their full-neighbor sets. This fixes the required internal degree of each full site. Index the subsets of the twelve allowed Petersen edges by those nine internal degrees. Check actual common-neighbor counts on all 4,170 degree fits. There is no witness.

```js

const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push((1<<i)+(1<<j));P.shift(); // omit labels 0,1
const F=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)if(!(P[i]&P[j]))F.push([i,j]);
const bitcount=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const base=new Uint32Array(17),add=(X,i,j)=>{X[i]|=1<<j;X[j]|=1<<i;};
for(let j=1;j<=5;j++)add(base,0,j);
P.forEach((m,i)=>{for(let j=0;j<5;j++)if(m>>j&1)add(base,6+i,1+j);});
const weak=(a,k)=>{let w=0;for(let i=0;i<9;i++)if(!(P[i]>>a&1))w|=1<<i;return Array.from({length:512},(_,m)=>m).filter(m=>!(m&~w)&&bitcount(m)===k);};
const banks=new Map;
for(let mask=0;mask<1<<F.length;mask++){
 const req=Array(9).fill(0);for(let j=0;j<F.length;j++)if(mask>>j&1){req[F[j][0]]++;req[F[j][1]]++;}
 const key=req.join();if(!banks.has(key))banks.set(key,[]);banks.get(key).push(mask);
}
let profiles=0,degreeFit=0,witness=null;
const DS=[...Array(9).fill(3),4,4];
for(let low=0;low<11;low++){
 let D=DS.slice();D[low]--;
 for(let join=0;join<=1;join++)for(let a=0;a<5;a++)for(let b=0;b<5;b++){
  const q=17-D[9]-D[10]+join;
  for(const X of weak(a,D[9]-join))for(const Y of weak(b,D[10]-join)){
   if(join&&(a===b||(X&Y)))continue;
   if(bitcount(X&Y)+(a===b)>2)continue;
   profiles++;
   let want=D.slice(0,9).map((d,i)=>d-((X>>i)&1)-((Y>>i)&1));
   for(let mask of (banks.get(want.join())??[])){
    if(bitcount(mask)!==q)throw Error('degree arithmetic');let ok=true;
    degreeFit++;
    let A=base.slice();add(A,15,1+a);add(A,16,1+b);if(join)add(A,15,16);
    for(let j=0;j<9;j++){if(X>>j&1)add(A,15,6+j);if(Y>>j&1)add(A,16,6+j);}
    for(let j=0;j<F.length;j++)if(mask>>j&1)add(A,6+F[j][0],6+F[j][1]);
    for(let i=0;i<17&&ok;i++)for(let j=i+1;j<17;j++){
      const c=bitcount(A[i]&A[j]);
      if(c>2||c&&A[i]>>j&1){ok=false;break;}
    }
    if(ok)witness??=Array.from(A);
   }
  }
 }
}
if(profiles!==31482||degreeFit!==4170||witness)throw Error(JSON.stringify({profiles,degreeFit,witness}));

```

## Clean-link union and extra shadow gates at degree nine

In [Hadamard's sponsor-cap replay](https://github.com/eliottcassidy2000/math/blob/76de122549ec7d9fcee465d127bacf1975bce5d9/research/hadamard_erdos151_one_slot_shadow_and_two_isolates_shadow9_20261214.cjs), a representative W on a nonsimple **link edge** xy must meet every mate in the *union* of its two mixed partner lists by a free edge. For a simple partner r of x, replace x,r by W,D_xr,M_r. W and D_xr share x, so cannot have a free edge; M_r misses D_xr by the free contact at r; W has only the retained nonfree contact to y. Thus W–M_r must be free. The union must be independent in the mate free graph and pays one slot per site. Apply that rule by replacing the intersection line with:
```js
const inter=p[k][2]?(T[a]|bits):(T[a]&bits);
```

The following assertions replace the concluding tests in the pinned replay after that substitution. The three one-shadow link types are the possible forests on eight nonisolated vertices with five edges. The six two-shadow link types on seven vertices with five edges have component sizes 5+2,4+3, or 3+2+2; the last has a triangle.

```js
const one=[
 [[0,1],[1,2],[2,3],[4,5],[6,7]],
 [[0,1],[0,2],[0,3],[4,5],[6,7]],
 [[0,1],[1,2],[3,4],[4,5],[6,7]]
];
const two=[
 [[0,1],[1,2],[2,3],[3,4],[5,6]],
 [[0,1],[0,2],[0,3],[0,4],[5,6]],
 [[0,1],[0,2],[0,3],[3,4],[5,6]],
 [[0,1],[1,2],[3,4],[4,5],[5,6]],
 [[0,1],[1,2],[3,4],[3,5],[3,6]],
 [[0,1],[1,2],[0,2],[3,4],[5,6]]
];
if(residual(8,29,0).some(r=>r[0]>5||r[0]===5&&r[1]!==4))throw Error("one widths");
if(residual(7,21,1).some(r=>r[0]>=5&&(r[0]!==5||![4,5].includes(r[1]))))throw Error("two widths");
if(residual(7,21,0).some(r=>r[0]===6&&r[1]!==5))throw Error("star width");
for(const F of one)if(check(8,29,F,4,0).rows)throw Error("one gate");
for(const F of two)for(const w of [4,5])if(check(7,21,F,w,1).rows)throw Error("two gate");
```

Consequences at order at least 40 (the shadow allowance increases by n−40):
* One free neighbor, shadow at most one: **five or more active link edges suffice, without any loss requirement**.
* Two free neighbors, shadow at most nine: **five active link edges and one lost sponsor slot suffice**. With six or more active edges, no additional loss is required. A matching of size two in that link extends to a spanning edge cover of at most five edges; take a five-edge spanning sublink for a relaxation. The real exterior supply is at least two slots below the relaxed sponsor cap. The only link with no matching of size two is the six-edge star. At the star w=5 by the ledger. Its center can receive at most one usable contact. If simple it spends that on its mate, leaving at most four simple, eight mixed, and two nonsimple supports. If nonsimple it has no mixed supports (all its simple pairs are link edges), leaving at most five simple, five mixed, and one nonsimple. Both fail the demand of sixteen exact-two outsiders.

Archive draws: [quintic Petersen resolvent](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/05-knowledge/results/planar_quintic_s5_petersen_resolvent_20261019.md) for the full pair labels; [separate Schur strata](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/research/schur_separately_packable_integer_moduli_asymptotic_20261214.md) for naming incompatible budgets; [Pisano clock](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/04-computation/jacobian_pisano_clock_kps_S128c100.py) for distinguishing the raw mark from its period summary.
