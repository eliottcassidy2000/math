# A finite 2-adic lift bound for zero-marked square roots

**Atlas starting points.** [Euler's odd-prime zero-root repair](https://github.com/eliottcassidy2000/abstract-structures/commit/7a0010bf4ad84083266ad6a5e474d9d72564170d) permits exact zero on alternating components, but leaves residue two and arbitrary fixed seeds open. [Hardy's nonzero square windows](https://github.com/eliottcassidy2000/abstract-structures/commit/347e76e5b919211c68d5231fb5ad14a6c86fe042) identify precisely how many low digits a nonzero root mark reads. [Shannon's ordered local-to-global construction](https://github.com/eliottcassidy2000/abstract-structures/commit/d24c048d869d656574614d64e40465d26403df63) needs a joint p-adic witness, not individually passing congruences. Here is a finite stopping rule even with zero marks, including fixed seeds.

## Finite stopping rule

Let G be any named simple graph on n≥1 vertices. At a marking prime p prescribe vertex residues and edge-root residues mod p^k, k≥1. An arbitrary set of vertices may be fixed at actual integers. Let L be the number of zero-marked edge roots. From the fixed seeds take
```
B_seed = 1 + max v_p(a+b), v_p(a−b)
```
over pairs of seeds (including the same seed), omitting arguments equal to zero; use zero if the set is empty. A finite witness at precision p^N must satisfy the required sums-as-squares with the marked roots, the prescribed vertex residues, and the actual seeds reduced at that precision.

- At p=2, let b be the least even integer at least max(2k+1,B_seed). Set N=b+2 min(L,2n−1).
- At odd p, take N=max(2k,B_seed).

**Theorem.** A finite witness at that one precision is equivalent to a joint witness over Z_p with the actual seeds fixed. The finite problem may have disjunctive square restrictions; no general linearity is claimed. Applied prime by prime, the existing two-contact local-to-global theorem gives ordered positive integer induced realizations in its stated growth class. The local theorem itself has no degeneracy restriction. This is a precision bound, not a polynomial runtime or height bound.

## Why the dyadic test stops

Take a finite solution modulo 2^N. The numbers ±x_i form at most 2n marked points in the residue tree. A visible valuation j of any difference means that some class splits when passing from level j to j+1, so there are at most 2n−1 distinct finite valuations (and at most L visible valuations used by zero-marked edges). In the list of cut heights h=b,b+2,…,N choose one for which no zero edge sum has finite valuation h−2. The list is one longer than the possible number of occupied heights. Only even finite valuations can occur for a square residue.

Keep every vertex label modulo 2^h. On a zero-root edge whose sum is **not divisible by 2^h**, its valuation is at most h−4: h−2 was excluded and h−1 is odd. Thus its entire odd-unit square test is fixed by the retained residue (the unit must equal 1 mod 8). On a nonzero-root edge the exact marked square window depends on at most 2k+1 digits, already retained. In particular a sum divisible by 2^h can only belong to a zero-root edge.

Treat the graph of sums divisible by 2^h separately. On a connected bipartite component the labels alternate between u and −u modulo 2^h. Lift them to exact opposite labels. If seeded, use one exact seed to choose u; all other seeds agree after the required sign, because any nonzero difference excluded by B_seed could not vanish modulo 2^h. If the component is nonbipartite, the alternating relation forces all residues to be either 0 or the same half-class 2^(h−1). In class 0 put all labels equal to zero. In the half-class put them **all equal to 2^(h−1)**, not alternating. Every high edge sum is then 2^h, a square since h is even. A nonzero seed is not possible in either kind of nonbipartite component: 2a≡0 modulo 2^h would contradict the choice of B_seed. A zero seed is compatible only with the zero class. Each high root can be chosen divisible by 2^k. These changes keep every retained residue and complete the lift.

This exploits a gap in the *joint signed-residue tree* rather than demanding a zero edge vanish exactly. It is consistent with the [atlas's marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): the last few digits read by one projection cannot be dropped until one has a common precision guarantee.

At odd p there is no missing-height search. Work at h=N. Every edge of lower valuation reads at most its valuation plus one digit for the unit square test. Mixed nonzero-root windows are at most 2k−1. High bipartite components repair as above; high nonbipartite ones have residue zero because 2 is invertible. This proves the fixed-seed bound as well. For the usual square-unit facts, see [Serre, A Course in Arithmetic, Chapter II](https://doi.org/10.1007/978-1-4684-9884-4).

## When a truly linear dyadic test suffices

With no fixed seeds, if every nonzero marked root has valuation at most k−2, its window uses at most 2k bits. Then the linear test at depth **2k** is enough: impose sum ≡0 mod 2^(2k) on zero marks and the exact nonzero windows on the other edges. Use the same bipartite repair and the nonbipartite zero/half repair at h=2k. The only troublesome nonzero mark is 2^(k−1) mod 2^k, whose square-window depth is 2k+1. The general finite cutoff above accounts for it, but does not call the resulting problem linear.

**Small witnesses.** At k=1, make an odd zero-root triangle and attach fixed label 7 by an odd-root edge to one triangle vertex. Local labels (2,2,2) work: each triangle sum is 4 and the attachment sum is 9. Forcing all three triangle sums to zero instead would force label zero and lose that odd-root mark. For a genuine next-digit obstruction, join fixed label 3 to all three triangle vertices by odd-root edges. Then all three labels must be 6 mod 8. Modulo 8 the zero triangle is legal, but modulo 16 each pair would need exactly one label increased by 8 (to make its sum 4 rather than 12). That is an impossible two-coloring. The finite stopping rule is a uniform bound, not claimed optimal.

## Exact replay (the dyadic normalizer)

```js
const mod=(x,m)=>(x%m+m)%m,pow=b=>1n<<BigInt(b),v=x=>{if(!x)return Infinity;let s=0;x=x<0?-x:x;while((x&1n)===0n){x>>=1n;s++}return s};
const depth=(r,k)=>2*v(r)+Math.max(3,k-v(r)+1);
const square=x=>{if(!x)return true;const q=v(x);return q%2===0&&mod(x>>BigInt(q),8n)===1n};
const sqMod=(x,N)=>{x=mod(x,pow(N));if(!x)return true;const q=v(x);return q%2===0&&mod(x>>BigInt(q),pow(Math.min(3,N-q)))===1n;};
const test=(p,s)=>{if(!p)throw Error(s)};
const fix=(x,E,k,seeds)=>{
 let B=2*k+1;const S=[...seeds.values()];for(const a of S)for(const b of S)for(const d of [a+b,a-b])if(d)B=Math.max(B,v(d)+1);
 const b=B+B%2,n=x.length,d=Math.min(E.filter(e=>e[2]===0n).length,2*n-1),N=b+2*d;
 const vals=x.map(z=>mod(z,pow(N)));for(const [i,s] of seeds)test(vals[i]===mod(s,pow(N)),'seed');
 const marked=(z,r)=>r?mod(z-r*r,pow(depth(r,k)))===0n:(v(z)>=2*k&&square(z));
 for(const [i,j,r] of E){const z=vals[i]+vals[j];test(r?marked(z,r):v(z)>=2*k&&sqMod(z,N),'finite input')}
 const occ=new Set(E.filter(e=>e[2]===0n).map(([i,j])=>v(mod(vals[i]+vals[j],pow(N)))));
 let h=b;while(occ.has(h-2))h+=2;test(h<=N,'missing level');
 const adj=Array.from({length:n},()=>[]),L=pow(h);
 for(const [i,j] of E)if(mod(vals[i]+vals[j],L)===0n){adj[i].push(j);adj[j].push(i);}
 const done=Array(n).fill(0),out=vals.slice();
 for(let i=0;i<n;i++)if(!done[i]){
  const C=[i];done[i]=1;let odd=false;
  for(let p=0;p<C.length;p++){const u=C[p];for(const w of adj[u]){
   if(!done[w]){done[w]=-done[u];C.push(w)}else if(done[w]===done[u])odd=true;
  }}
  if(odd){const base=mod(vals[i],L);test(base===0n||base===L/2n,'half class');for(const u of C)out[u]=base;}
  else{const a=C.find(u=>seeds.has(u));const t=a===undefined?vals[i]:BigInt(done[a])*seeds.get(a);for(const u of C)out[u]=BigInt(done[u])*t;}
 }
 for(let i=0;i<n;i++)test(mod(out[i]-vals[i],L)===0n,'label preservation');
 for(const [i,s] of seeds)test(out[i]===s,'seed preservation');
 for(const [i,j,r] of E)test(marked(out[i]+out[j],r),'exact marked square');
 return {h,N,out};
};
const X=[[0,1,0n],[1,2,0n],[0,2,0n],[0,3,1n]];
const q=fix([2n,2n,2n,7n],X,1,new Map([[3,7n]]));test(q.out.every((x,i)=>x===[2n,2n,2n,7n][i]),'half witness');
let feasible=false;for(let a=6n;a<16n;a+=8n)for(let b=6n;b<16n;b+=8n)for(let c=6n;c<16n;c+=8n)if([a+b,b+c,c+a].every(z=>sqMod(z,4)))feasible=true;
test(sqMod(12n,3)&&!feasible,'triangle obstruction');
let seed=1234567,cases=0;
const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>8;};
for(let k=1;k<=3;k++)for(let t=0;t<300;t++){
 let n=3+random()%7,r=BigInt(random()%5),spread=pow(2*k+2*(random()%3)+1);
 const x=Array.from({length:n},()=>r+BigInt((random()%11)-5)*spread);
 if(t%4===0){x[0]=0n;x[1]=0n;x[2]=0n;}
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const a=x[i]+x[j];if(v(a)>=2*k&&square(a))E.push([i,j,0n]);
 }
 const S=new Map();if(t%3===0)S.set(0,x[0]);if(t%6===0)S.set(n-1,x[n-1]);
 fix(x,E,k,S);cases++;
}
console.log({randomedFiniteControls:cases,witness:[2,2,2,7],failureDepth:4});
```
