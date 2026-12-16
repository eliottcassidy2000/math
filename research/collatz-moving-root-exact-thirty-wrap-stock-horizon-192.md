# Moving the actual root attains the exact distance-192 stock horizon

The [fixed-root stock cliff](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) stops at distance 136 in its centered square. Moving the root while preserving the exact original ratios, offsets, two branches and cap restores **all 72 physical products of the forced mask 584**. The exact length 888 at distance 192 is attained in a common radius floor(M/2) square on infinitely many actual roots on both rails. No larger multiple of eight can attain the weighted length 37d/8 on either sufficiently large root progression in this model. This is absolute incidence coding using one raw parity comparison per mask; it is not the raw lower-versus-upper decoder or a descent bound.

## The product stock is itself invariant

Use the ten affine smaller orders m_i=(a_i M+d_i)/b_i from the [actual rooted board](https://github.com/eliottcassidy2000/math/blob/a044b53e72e0c17be7dab987db70a8ef25645f4a/research/weil-collatz-three-wrap-full-order-identification.md), and larger orders m_i+12. Both orders are odd. Along M=r+371712z all the parity-changing intervals for P<31M are, once M is large,
```
j m_i <= P < j m_i + 12j,     1<=j<=30 .
```
Indeed the two quotients differ by at most one there, and difference one occurs precisely in these intervals. Equal slopes have fixed offsets. For different slopes the entire groups of intervals are disjoint from z=40 onward, as checked by comparing adjacent slope group extrema at z=40; their separation only increases. The product cap is compared in the same affine coordinates: a group with larger slope is excluded, equal slope tests its fixed offset, and a smaller slope is entirely inside for sufficiently large z. Thus the union of 30 nonzero masks and their distinct-product counts stabilize identically on both signed progressions. The exact count of mask 584 is 72, all at the single slope 216/11. The signed mask certificate forces 3d/8 such reads at minimum length, so d<=192.

## Make every selected product a literal cell

Take 24 copies of the known distance-eight increment, yielding 888 products with distance exactly 192. Every required mask has enough different items on its stable product list. Each selected product is a fixed `P_i(z)=A_i z+B_i`. Choose a separate fixed prime q_i>62 not dividing A_i. Prescribe one residue of z so q_i divides P_i(z), and then glue all residues once by CRT. For all large roots on that progression q_i<=M/2 and P_i(z)/q_i<31M/q_i<M/2. Products remain distinct. Individual raw read errors are still charged by individual cells. The exact replay below checks the 888 factorizations with the original orders on both rails.

This separates the integer interval stock from the factorization stock: the first is an invariant of the affine chart, while the second can be restored without changing the chart's masks. Compare the [degree-seven interpolation](https://github.com/eliottcassidy2000/math/blob/f756faf4b2610b850aa44eb68c4a55b08b5fde25/research/collatz-three-wrap-degree-seven-interpolated-centers.md) for shrinking a crop without moving its eight observed centers. The 192 ceiling does not obstruct widening the merger, changing its offsets, increasing the wrap cap, or allowing more than the minimum number of cells.

```js

const LA=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]],W=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]],H=[[783,-2],[8,2],[2,-1],[256,1],[960,-1],[383,-1],[32,1],[4,1],[146,1],[64,2],[72,-1],[16,-1],[36,-1],[512,1],[520,-1],[895,3]],B=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;},cut=(a,L)=>L.reduce((s,[v,w])=>s+w*p(v&a),0);
for(let rail=0;rail<2;rail++){
const r=rail?148683:223017,L=371712, z0=40, groups=new Map();
const append=(i,j,a,b,d)=>{const slope=j*a*242/b,delta=j*(a*r+d)/b;if(!Number.isInteger(delta)||!Number.isInteger(slope))throw Error('integral slope');
if(!groups.has(slope))groups.set(slope,[]);
groups.get(slope).push([i,delta,delta+12*j]);};
LA.forEach(([a,b,d],i)=>{if(rail)d=12*(a-b)-d;for(let j=1;j<=30;j++)append(i,j,a,b,d);});
const arr=[...groups].sort(([a],[b])=>a-b);
const rigid=arr.every(([l,ranges],i)=>i===0||Math.max(...arr[i-1][1].map(x=>x[2]))+arr[i-1][0]*1536*z0<=Math.min(...ranges.map(x=>x[1]))+l*1536*z0);if(!rigid)throw Error('not stable');
const masks=new Map(),loc=new Map();
for(const [sl,ints] of arr)for(let J=Math.min(...ints.map(x=>x[1]));J<Math.max(...ints.map(x=>x[2]));J++){
 if(sl>31*242 || sl===31*242&&J>=31*r)continue;
 let m=0;for(const [i,a,b] of ints)if(a<=J&&J<b)m^=1<<i;
 if(m){masks.set(m,(masks.get(m)??0)+1);if(!loc.has(m))loc.set(m,[]);loc.get(m).push([sl,J]);}
}
if([...masks].some(([a])=>cut(a,W)>8||cut(a,W)===8&&cut(a,H)!==(a===584?8:0)))throw Error('dual');
const bank=B.flatMap(([mask,n])=>loc.get(mask).slice(0,24*n));
if(bank.length!==888||Math.min(...Array.from({length:1023},(_,i)=>B.reduce((u,[a,n])=>u+24*n*p(a&(i+1)),0)))!==192)throw Error("code");
const mod=(x,m)=>(x%m+m)%m;
function inv(a,b){let m=b,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("inverse");return mod(x,m);}
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
let next=101,z=0n,Q=1n;
const reads=bank.map(([a,b])=>{
 while(!prime(next)||a*1536%next===0)next++;
 const q=BigInt(next++),A=BigInt(a)*1536n,B=BigInt(b);
 z+=Q*mod((-B-A*z)*inv(mod(A*Q,q),q),q);Q*=q;return [q,A,B];
});
z+=Q;
const m0=BigInt(r)+371712n*z;
const orders=LA.map(([a,b,d])=>{if(rail)d=12*(a-b)-d;const N=BigInt(a)*m0+BigInt(d);if(N%BigInt(b))throw Error("order");return N/BigInt(b);});
const dist=new Map();
for(const [q,A,B] of reads){
 const prod=A*z+B;
 if(prod%q||2n*q>m0||2n*(prod/q)>m0||prod>=31n*m0||dist.has(prod))throw Error("unphysical");
 const mask=orders.reduce((a,m,i)=>a|Number(((prod%m)^(prod%(m+12n)))&1n)<<i,0);
 dist.set(prod,mask);
}
for(const [mask,n] of B)if([...dist.values()].filter(x=>x===mask).length!==24*n)throw Error("physical mask");
console.log({rail,n:masks.size,stock:masks.get(584),stockDetail:loc.get(584).map(x=>x[0]).filter((x,i,a)=>!i||x!==a[i-1]),min:Math.min(...B.map(([m,n])=>Math.floor(masks.get(m)/n))),tight:B.map(([m,n])=>[m,Math.floor(masks.get(m)/n)]).filter(x=>x[1]<30)});
}
```
