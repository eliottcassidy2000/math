# A two-append test with arbitrary gap filters and no hull

The [restricted-band two-append algorithm](https://github.com/eliottcassidy2000/math/blob/7100ead1b26a39dfad2f41e5ef071cb98d985bd8/research/gilbreath-exact-two-append-on-restricted-gap-bands.md) works for one interval. There is a simpler exact test in the same O(n(K+1)) arithmetic time, with O(K+1) scratch space, which accepts **any predicate on the first gap**. It directly returns the *smallest* permitted gap that opens a hole, without binary search. Examples include wheel phases, disjoint windows, or primality of the proposed endpoint; testing primality does not imply it is the actual next prime.

Assume the old edge a of length n has no holes on [0,1+Σa]. Let K=max(1,max a). A subceiling first gap x generates y_0=x and y_(i+1)=|y_i−a_i|. Use c_i=1 for a full interval test on the new edge or c_0=2 and c_i=1 otherwise to test only positive second gaps.

## At most two gates before the first core entry

Once y_t≤K it stays in [0,K]. For t>0 the preceding folds subtract, so its original label is x=Σ_(j<t)a_j+v where v=y_t. Exactly the entry values K−a_(t−1)+1,…,K are possible. At t=0 all 0≤v≤K are possible. These labeled entry ranges partition all original inputs in the old ceiling: every such input enters by t=n since the final value is ≤1. Filter the label itself, not the later folded residue.

For any i<t−2, the second-neighbor suffix includes a term y_(i+2)>K, while y_i−y_(i+1)=a_i≤K. So that gate **cannot** be bad. At i=t−1 the gate fails iff a_(t−1)>c_(t−1)+F_t(v)−v; at i=t−2 it fails iff a_(t−2)>c_(t−2)+F_t(v). Here F_t(v) is the complete suffix sum including v. These comparisons cover every pre-entry gate. No envelope of high branches is needed.

Inside the core, use backward DP for F_t(v) and G_t(v), the Boolean flag for some bad gate at or after t. With z=|v−a_t|,

    F_t(v)=v+F_(t+1)(z),
    G_t(v)=[v>c_t+F_(t+1)(z)] OR G_(t+1)(z).

Initialize F_n(v)=v and G_n(v)=[v>1]. When scanning a layer, test its admissible entry labels against G_t and the two pre-entry gates. The labels are disjoint and total at most 1+Σa, so a completely unrestricted Boolean filter costs at most one predicate evaluation per possible gap. A witness can be replayed by one forward fold to name its failed gate.

### Reference implementation

```js
function firstBad(a,allow,positive=true){
 const n=a.length,K=a.reduce((m,v)=>Math.max(m,v),1);
 let F=Array.from({length:K+1},(_,x)=>x),G=F.map(x=>x>1);
 let P=a.reduce((s,x)=>s+x,0),ans=null;
 const U=P+1,T=i=>1+Number(positive&&i===0);
 for(let t=n;t>=0;t--){
   for(let v=t?K-a[t-1]+1:0;v<=K;v++){
     const x=v+P;if(x<1||x>U||(ans!==null&&x>=ans)||!allow(x))continue;
     if(G[v]||(t>=1&&a[t-1]>T(t-1)+F[v]-v)||(t>=2&&a[t-2]>T(t-2)+F[v]))ans=x;
   }
   if(t){
     const i=t-1,b=a[i],H=[],J=[];
     for(let x=0;x<=K;x++){
       const y=Math.abs(x-b);H[x]=x+F[y];J[x]=G[y]||x>T(i)+F[y];
     }
     F=H;G=J;P-=b;
   }
 }
 return ans;
}
```

On (4,2,1), no positive hole is returned for labels 2–4; restricting to labels 0 mod 3 returns 6. Exhaustive comparison of the smallest witness against direct folding passed **85,736** checks: all 10,717 hole-free edges through length 7 and height 4, four distinct gap filters per edge, and both definitions of the new renewal interval. This is a two-append decision tool, not a bound on the actual consecutive-prime gaps or indefinite renewal.
