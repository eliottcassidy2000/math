# Arbitrary sparse fixed-width interval banks: an exact finite frontier

[Littlewood's length-menu theorem](https://github.com/eliottcassidy2000/math/blob/a68923c6b11586aeb6651013043a3bc6c8b44d7a/research/littlewood-gilbreath-binary-single-high-exact-length-class-width-capacity.md) prices complete length classes. Here individual physical intervals may be bought separately. This gives an exact algorithm, linear in the number K of compressed slots at fixed maximum length w and required distance d, for an arbitrary known binary target word and arbitrary nonnegative costs per physical interval. Distance d means opposite-colored slots must have report vectors differing in at least d coordinates, so d=2t+e+1 handles t lies and e known erasures. The whole-span report, if present, is constant and can be omitted.

## Sufficient state

Scan the left endpoint i of physical intervals from left to right. Once the intervals starting at i are chosen, the answer vector at slot i is final. So are all pair distances between i and earlier slots.

An interval of length at most w cannot contain both i and j≤i−w. Their answer supports are disjoint, hence their distance is the sum of the two answer weights. Keep only the minimum old weight for each color, capped at d (the sentinel d also represents an empty old list). When checking a new slot, the opposite-color minimum is both necessary and sufficient for all distant pairs. There is no need to store the old words or a moment of their weights.

For slots j in i−w+1,…,i−1 keep their exact weights (at most U=w(w+1)/2), and keep the active physical interval masks by starting position. Common support size at i and j is the number of selected, still active intervals whose start is ≤j. Thus the exact distance to the near slot j is h(i)+h(j)−2·common(i,j), and every opposite-colored near slot can be checked locally. Colors of previous slot positions are part of the known input, not another state component.

At each step enumerate the at most 2^w subsets of available intervals starting at i, apply both tests, shift the weight history, advance the two old minima, and discard intervals that expire before i+1. Merge identical resulting states by taking the cheaper predecessor. Future tests and prices depend only on this state, so the recursion is exact and reconstructs a named minimum bank. The active masks have at most w(w−1)/2 bits: a start a in i−w+1,…,i−1 has only lengths large enough to reach i represented. A bound on the number of states per step is

    2^(w(w−1)/2) · (U+1)^w · (d+1)^2.

With backpointers instead of copying complete paths this gives O(K·f(w,d)) time and witness storage. The same argument applies to several target colors by keeping one old minimum per color and testing the minimum over all differing colors. This is a fixed-bank result, not an adaptive strategy.

For example, at width 3 and distance 3, the binary words 000111000111 and 001100001111 have optimum counts **8** and **10**, respectively, despite identical length, color totals and cyclic transition count. At width 2 the counts for distance 3 are **12** and **11**, so changing the width reverses which word is easier. The replay returns actual optimal interval lists. It also checks all 656 nonconstant color/width/distance cases through K=6 and widths up to 3 against unrestricted sparse-bank enumeration (color complements give equivalent cases).

```js
function sparse(C,w,d,weight=()=>1){
 const K=C.length, pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 // rows[j] is the length mask at start i-w+1+j, stripped of lengths not reaching i.
 let D=new Map();
 const key=(r,q,m)=>r.join(',')+'|'+q.join(',')+'|'+m.join(',');
 let empty={r:Array(w-1).fill(0),q:[],m:[d,d],cost:0,Y:[]};
 D.set(key(empty.r,empty.q,empty.m),empty);
 for(let i=0;i<K;i++){
  const E=new Map(),max=Math.min(w,K-i);
  for(const x of D.values()){
   let prev=x.q.slice(),m=x.m.slice();
   if(prev.length===w)m[C[i-w]]=Math.min(m[C[i-w]],prev.shift());
   for(let v=0;v<1<<max;v++){
    if(K<=w&&i===0&&(v>>(K-1)&1))continue; // trusted whole span has constant report
    let r=[...x.r,v],H=r.map(pop),h=H.reduce((a,b)=>a+b,0);
    if(h+m[1-C[i]]<d)continue;
    let bad=false,share=0;
    for(let p=0;p<prev.length;p++){
      const j=i-prev.length+p;
      if(!p)for(let a=0;a<=j-(i-w+1);a++)share+=H[a];
      else share+=H[j-(i-w+1)];
      if(C[i]!==C[j]&&h+prev[p]-2*share<d){bad=true;break;}
    }
    if(bad)continue;
    let c=x.cost,Y=x.Y.slice();for(let l=1;l<=max;l++)if(v>>(l-1)&1){c+=weight(i,i+l);Y.push([i,i+l]);}
    r=r.slice(1).map((a,j)=>{let age=w-1-j;return a&~((1<<age)-1);});
    const q=prev.concat(h),k=key(r,q,m),p=E.get(k);
    if(!p||c<p.cost)E.set(k,{r,q,m,cost:c,Y});
   }
  }
  D=E;
 }
 let best={cost:Infinity,Y:[]};for(let x of D.values())if(x.cost<best.cost)best=x;return best;
}
function census(K,w){
 const A=[];for(let i=0;i<K;i++)for(let j=i+1;j<=Math.min(i+w,K);j++)if(i||j!==K)A.push([i,j]);
 const full=[];
 for(let i=0;i<K;i++)for(let j=i+1;j<K;j++){let x=0;for(let k=0;k<A.length;k++){let [u,v]=A[k];if((u<=i&&i<v)!==(u<=j&&j<v))x|=1<<k;}full.push([i,j,x]);}
 const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 let cases=0;for(let c=0;c<(1<<(K-1));c++){
  let C=Array.from({length:K},(_,i)=>c>>i&1);
  let F=full.filter(([i,j])=>C[i]!==C[j]); if(!F.length)continue;
  let b=Array(2*w+1).fill(Infinity);b[0]=0;
  for(let m=0;m<1<<A.length;m++){
   let k=pc(m);if(k>=b[1]&&k>=b[2*w])continue;
   let z=2*w;for(let [,,x] of F){z=Math.min(z,pc(x&m));if(!z)break;}
   for(let d=1;d<=z;d++)b[d]=Math.min(b[d],k);
  }
  for(let d=1;d<=2*w;d++){
    const z=sparse(C,w,d);
    if(z.cost!==b[d])throw Error(JSON.stringify({C,w,d,z,b:b[d]}));cases++;
  }
 }
 return cases;
}
console.log([Array.from({length:5},(_,i)=>i+2).map(K=>Array.from({length:Math.min(3,K-1)},(_,j)=>census(K,j+1))), ...['000111000111','001100001111'].map(x=>[2,3].map(w=>sparse([...x].map(Number),w,3)))]);
```

## Three archive transfers
- [S197 bounded-backward-span ribbon frontier](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/session197/ribbon/PROOF.md): bounded physical span gives a finite live window, without discarding marks still reachable from the next address.
- [October Zeckendorf charge guard](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/zeckendorf_guard_automaton_20261003.md): by design the retained register is sufficient, rather than just matching a coarse color on a finite prefix. Here it is the old minimum per color that remains legal to forget everything else around.
- [May S15 good-cut gas](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/quotient-transport-and-good-cut-gas.md): keep interval contacts as physical input to the quotient. In this problem the old coordinates cease to interact exactly once their supports are disjoint.

Coarse latent labels only, not a consecutive-prime or leading-wall theorem.
