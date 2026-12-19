# Rule 126 crossing triples obey a second-order recurrence

2026-12-19. In the public single-seed orbit, count positive-column triples of equally spaced live times with the earliest time in the preceding block and the last two in the block of size $2^m$. Sum over all lags and retain the column and first time in each count, as in the [three-mask lag formula](https://github.com/eliottcassidy2000/math/blob/086dbc7bac32b09943665342e642a7c8f45ca3b3/research/rule126-cross-reset-triples-exact-lag-counts.md). This is a Rule 126 control, not a Rule 30 prize result.

**Result.** The totals start $0,1,3,11,39,139,495,1763,6279,22363$, indexed from $m=0$, and satisfy
$$T_{m+2}=3T_{m+1}+2T_m.$$
Thus the generating function is $z/(1-3z-2z^2)$ and the limiting multiplicative growth per dyadic level is $(3+\sqrt{17})/2$. The totals also count tilings of a length-$m-1$ strip by three monomer colors and two domino colors. That consequence uses only the recurrence; no cell-to-tiling bijection is claimed. One lag separately requires only one digit pass, by fixing its bits in the same transfer.

**Independent parallel result.** [Euclid's Gray-incidence transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/a3514941ba2c74f32781e085cd3f3090224e46bc/abstract-concepts/rule126-cross-reset-triples-total-recurrence.md) independently gives the same total recurrence and identifies the half-width ordered panel count, without a bijection. The transfer here passes a named lag through as input and checks its slices separately.

**Proof.** In the cited mask formula write $y=2s+\varepsilon$, $v=h-1-u$, $w=u+h$, $k=2u+1-h-y$, $p=h+y$, and $q=y-h$. The loop ranges are equivalent to $u,h,y\in[0,2^m)$, $v\ge0$, $w<2^m$, and $k\ge0$. Those inequalities imply $h\ge1$ and $v<2^{m-1}$ for any accepted word. Read the bits of $(u,h,y)$ from low to high. Keep the five signed carries of $(w,v,k,p,q)$ and the previous bits of $(u,w,v)$. The multiplier two in $k$ uses the previous bit of $u$. Starting with bit index one, apply the first mask by checking that the current bit of $y$ lies under the previous bit of $u$; the second uses the current bit of $p$ under the previous bit of $w$; the third forbids the current bit of $q$ overlapping the previous bit of $v$. The latter is valid because the added $2^m$ in the third operand cannot affect bits below $m$, and the top bit of $v$ is zero. At the end, check the remaining high bit of $p$ against the last bit of $w$ and handle the omitted high contribution of $2u$ to $k$. The final carries for $w$ and $v$ must be zero; their opposite inequalities already follow from the lengths of the input words.

The replay constructs **all 17 reachable states**, giving a 17-dimensional integer transfer matrix $M$. With initial row $a$ and final indicator column $b$, the discrepancy at index $j$ is $aM^j(M^2-3M-2I)b$. The code verifies that it is zero for $j=0,\dots,16$. Cayley–Hamilton then makes every subsequent discrepancy zero. This is a finite proof certificate for all $m$, not a recurrence fit to empirical terms. Independently, the fixed-lag slices agree with the direct three-mask sum on all 1,022 pairs $(m,h)$ for $1\le m\le9$ and $0\le h<2^m$.


```js
function bylag(L,h) {
 let total=0;
 for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
 for(let e=0;e<2;e++)
 for(let s=0;2*s+e<=2*u+1-h;s++)
 if (!(s&~u) && !((s+((h+e)>>1))&~(u+h)) &&
     !((h-1-u)&(s+((L-h+e)>>1)))) total++;
 return total;
}
// state: carries of w=u+h, v=h-u-1, k=2u+1-h-y,
// p=h+y, q=y-h; previous bits u,w,v; flag for low digit.
const first=[0,-1,1,0,0,0,0,0,1];
const states=[first], key=a=>a.join(","), ids=new Map([[key(first),0]]), adj=[];
function good(a){return a[0]===0&&a[1]===0&&a[2]+a[5]>=0&&(a[3]&~a[6])===0&&a[7]===0;}
function step(a,u,h,y){
 const [W,V,K,P,Q,U,bw,bv,init]=a;
 const w=W+u+h, v=V+h-u, k=K+(U)-h-y, p=P+h+y,q=Q+y-h;
 if(!init&&((y&~U)||((p&1)&~bw)||((q&1)&bv)))return null;
 return [w>>1,v>>1,k>>1,p>>1,q>>1,u,w&1,v&1,0];
}
for(let i=0;i<states.length;i++){
 let A=[];for(let z=0;z<8;z++){
  let b=step(states[i],z>>2,(z>>1)&1,z&1);if(!b)continue;
  let k=key(b);if(!ids.has(k)){ids.set(k,states.length);states.push(b);}
  A.push(ids.get(k));
 }adj.push(A);
}
function total(m){
 let A=states.map((_,i)=>i===0?1n:0n);
 for(let j=0;j<m;j++){let B=states.map(()=>0n);for(let i=0;i<A.length;i++)for(let k of adj[i])B[k]+=A[i];A=B;}
 return A.reduce((s,a,i)=>s+(good(states[i])?a:0n),0n);
}
function oneLag(m,H){
 let A=states.map((_,i)=>i===0?1n:0n);
 for(let j=0;j<m;j++){const B=states.map(()=>0n),h=Math.floor(H/2**j)%2;
  for(let i=0;i<A.length;i++)for(const u of [0,1])for(const y of [0,1]){
   let b=step(states[i],u,h,y);if(b)B[ids.get(key(b))]+=A[i];
  }A=B;
 }return A.reduce((s,a,i)=>s+(good(states[i])?a:0n),0n);
}
const N=states.length;if(N!==17||total(0)!==0n||total(1)!==1n)throw Error("state basis");
for(let j=0;j<N;j++)if(total(j+2)!==3n*total(j+1)+2n*total(j))throw Error("certificate");
let tests=0;
for(let m=1;m<=9;m++)for(let h=0;h<2**m;h++){
 if(oneLag(m,h)!==BigInt(bylag(2**m,h)))throw Error([m,h]);tests++;
}
if(tests!==1022)throw Error(tests);
```
