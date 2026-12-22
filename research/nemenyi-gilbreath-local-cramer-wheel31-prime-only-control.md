# One prime-only control produces local-cap counterfeits through wheel 31

Extends [wheel17 exact local-cap restoration](https://github.com/eliottcassidy2000/math/blob/2cf2e64d566b44dae746dfcf837565c6e32d7315/research/nemenyi-gilbreath-local-cramer-cap-wheel17-exact-restoration.md). A stronger wheel does not stop the same initial control: all its values are themselves primes! Preserve the true prefix through p_9=31, then select the increasing but NOT consecutive primes

    41,53,67,79,97,103,113,131,151,173,199,227,229.

At rank 22 the half-gap apex is 5, and the full leading wall first fails at depth 23. This control even preserves ALL actual small primes up to the larger wheel cutoff 31 in their original ranks. It is the later restoration, not the production of the bad cone, that pays for admitting composite labels.

The exact indexed mod-4 labels are unchanged throughout. For each wheel below, the globally capped (154), locally capped (gap<=log²(left endpoint), x>=11) tape restores to the actual prime tape at the following rank and value. From then on the entire million-gap actual exterior and terminal 16,290,089 are retained.

| wheel | restoration rank | restored prime | max changed full gap | reconstruction checksum |
|---:|---:|---:|---:|---:|
|19|6097|60493|46|3585089058|
|23|9342|97103|56|2507614277|
|29|13257|142939|56|1652967640|
|31|19276|215893|66|1355882052|

The checksum is sum of (i+1) times the ith supplied label after rank9, modulo 2^32. These are exact finite countermodels: not actual-prime failures, not independent disjoint grafts, and not a growing-wheel asymptotic theorem. In particular the increasing restoration ranks quantify a real price paid by stronger wheels.

## Exact replay

Use the preceding variable-cap interval-union algorithm; all runs have at most two reachable intervals at any rank. To make this independent of floating-point cap rounding, compute a strict rational lower bound on log(x) with eight positive atanh terms and downward rounding, then use its squared floor. This can only tighten the local cap. There is one ambiguous floor in the entire preparatory bank, which is handled conservatively. For positions >=300000, the original actual cap 154 is already below log²(x), as certified in the earlier local-cap proof. The replay needs primes only up to 3 million to bound the restoration search, not the actual million-gap exterior.

```js
let M=3000000,F=new Uint8Array(M+1),p=[];
for(let q=2;q*q<=M;q++)if(!F[q])for(let j=q*q;j<=M;j+=q)F[j]=1;
for(let x=3;x<=M;x+=2)if(!F[x])p.push(x);
const Q=1000000000n;function al(a,b){let o=0n,aa=a,bb=b;for(let j=0;j<8;j++){o+=2n*Q*aa/(BigInt(2*j+1)*bb);aa*=a*a;bb*=b*b;}return o}
let l2=al(1n,3n),A=new Uint8Array(300001);
for(let x=3;x<=300000;x+=2){let k=31-Math.clz32(x),b=1n<<BigInt(k),l=BigInt(k)*l2+al(BigInt(x)-b,BigInt(x)+b);A[x]=Math.min(154,Number(l*l/(Q*Q)));}
let exactCap=x=>x>=300000?154:A[x];
function restore(p,c,m,k,x,limit){let cap=x=>exactCap(x),wheel=p.filter(q=>q<=c),A=Array.from({length:m},()=>[]),blocked=new Uint8Array(p[limit]+1);for(let q of wheel)for(let y=q;y<blocked.length;y+=q)blocked[y]=1;for(let y=3;y<=p[limit];y+=2)if(!blocked[y])A[y%m].push(y);
function lb(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m;}return l}
let breaks=A.map(a=>a.flatMap((x,i)=>i+1<a.length&&a[i+1]-x>cap(x)?[i]:[]));
let a=A[x%m],i0=lb(a,x);if(a[i0]!==x)return {invalid:x};let rs=[[i0,i0]],layers=[rs],end=-1,maxRuns=1;
for(let i=k;i<=limit;i++){let a=A[p[i]%m],q=lb(a,p[i]);if(a[q]===p[i]&&rs.some(([u,v])=>u<=q&&q<=v)){end=i;break;}if(i===limit)break;let nb=A[p[i+1]%m],b=breaks[p[i]%m],spans=[];function push(L,R){let u=lb(nb,L),v=lb(nb,R+1)-1;if(u>v)return;let last=spans.at(-1);if(last&&u<=last[1]+1)last[1]=Math.max(last[1],v);else spans.push([u,v]);}
for(let [u,v] of rs){let pos=lb(b,u),l=u;while(pos<b.length&&b[pos]<v){let r=b[pos++];push(a[l]+1,a[r]+cap(a[r]));l=r+1;}push(a[l]+1,a[v]+cap(a[v]));}if(!spans.length)return {dead:i+1};rs=spans;layers.push(rs);maxRuns=Math.max(maxRuns,rs.length);}
if(end<0)return {notRestored:limit,maxRuns,first:A[p[limit]%m][rs[0][0]],last:A[p[limit]%m][rs.at(-1)[1]]};
let y=p[end],tail=[y];for(let i=end-1;i>=k;i--){let a=A[p[i]%m],idx=lb(a,y)-1,found=false;for(let [u,v] of [...layers[i-k]].reverse()){let r=Math.min(v,idx);if(r<u)continue;let x=a[r];if(x+cap(x)<y)continue;tail.push(x);y=x;found=true;break;}if(!found)throw Error("back");}tail.reverse();return {end,tail,maxRuns};}
const path=[41,53,67,79,97,103,113,131,151,173,199,227,229];
let a=[2,...p.slice(0,10),...path],depth=0,first=0;
while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));depth++;if(!first&&a[0]!==1)first=depth;}
if(first!==23)throw Error("wall");
for(let [c,K,cs] of [[19,6097,3585089058],[23,9342,2507614277],[29,13257,1652967640],[31,19276,1355882052]]){
 let r=restore(p,c,4,22,229,p.length-1);
 if(r.end!==K)throw Error("restore rank");
 let w=path.concat(r.tail.slice(1)),prev=p[9],wheel=p.filter(q=>q<=c),max=0,sum=0;
 for(let i=0;i<w.length;i++){let y=w[i],g=y-prev;if(g<=0||g>exactCap(prev)||wheel.some(q=>y%q===0)||y%4!==p[10+i]%4)throw Error("physical");max=Math.max(max,g);sum=(sum+Math.imul(i+1,y))>>>0;prev=y;}
 if(p[r.end]!==prev||sum!==cs)throw Error("endpoint");
 console.log({c,end:r.end,endpoint:prev,max,sum,runs:r.maxRuns});
}
```

## Three historical mechanisms

- [One-edge exact branch capacity and actual prime octet](https://github.com/eliottcassidy2000/math/blob/eb3b315175ef400aebec21f0b19b17ae55582e69/research/gilbreath_one_edge_exact_branch_capacity_actual_prime_octet_20261214.md): a fixed actual residue tape may still admit different branches. Here the control uses actual primes, but it is their skipped intermediate primes that destroy consecutiveness.
- [Full-cone midpoint binary lift](https://github.com/eliottcassidy2000/math/blob/d936ef8de55c3214aae85d41459f21c69ac88317/research/gilbreath_full_cone_midpoint_binary_lift_actual_primes_20261214.md): the first surviving hidden bit is a physical comparison reversal. The parity read remains true at all depths in these grafts, even while the integer leading value is wrong.
- [Mixed collar minimal continuation state](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md): a short valid collar does not imply full continuation compatibility. Here the right-edge failure is fixed by a short control, while the complete restoration state needs 19,276 ranks at wheel31.

A next stronger wheel must preserve the actual 37 in its proper rank if its small-prime prefix is fixed. The above control skips 37, so it cannot be relabeled as a wheel-37 certificate without changing the assumptions. A deeper control search is needed.
