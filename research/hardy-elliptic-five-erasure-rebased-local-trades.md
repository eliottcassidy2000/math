# Five erasures: two natural routes to 26 fail even after rebasing

The [cyclic witness at 27](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md) and the [25-lane parity–Gram obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md) leave 26 or 27. The following two exact exclusions allow the entire named basis to change, not just the columns.

| Starting bank | Operation | Largest rank of eligible new names |
|---|---|---:|
| The 24-lane Piret-trade witness | Add any two distinct unused lanes | 3 |
| Euler's 25-lane intermediate Piret-trade bank | Add any one unused lane | 2 |
| Any of the 12 cyclic 27-lane banks at distance six | Drop two lanes, insert one, allowing any rebasing | 4 |

The first check strengthens [Weil's fixed-basis repair test](https://github.com/eliottcassidy2000/math/blob/562c036e3e27df0d5d9e1bf20cbf3ddf74255cc0/research/weil-elliptic-24-lane-fifth-erasure-collision-and-repair.md). Among the \(\binom{487}{2}=118341\) augmentations of the displayed 24-lane witness, the eligible-rank counts for 0,1,2,3 are **110317, 7137, 870, 17**. On the 25-lane parent they are **387, 97, 2, 0**. The parent and final columns are taken from [the Piret trades](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md); the exact same first histogram results in either basis.

The last check strengthens [Heraclitus's fixed-basis cyclic trades](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md). It covers all 4,212 deletion pairs in 468 cyclic orbit representatives. Across the 152,256 ambient-compatible insertions (including reinserting one deleted column), the eligible-rank counts for 0,1,2,3,4 are **48630, 80994, 20334, 2292, 6**. This independently agrees with [Hadamard's rank ceiling](https://github.com/eliottcassidy2000/math/blob/b1d4e5859c008b4108ce6be6dd5fe935a99fe9e6/research/hadamard-elliptic-five-erasure-cyclic-26-rebasing-obstruction.md). In these counts, different move descriptions can produce the same final bank, and the cyclic orbit representatives are not canonical final-bank isomorphism types.

## Reduction to eligible rows, not bases

For each nonzero selector \(r\), evaluate all \(u\ne0,r\) outside \(r\)'s support. The selector is eligible exactly when every such evaluation has weight at least six, with the necessary row-weight range 7–9. A new named basis exists if and only if the eligible selectors span rank nine. Necessity of the range: distance-six projections require a support of size at least six and a length-17 or longer complement; a weight-six row would have to be disjoint from every other named row, making its six columns identical. The same argument shows any valid ambient code has minimum at least seven: a weight-six word outside the named rows would be disjoint from them all, also impossible. These filters use [the residual bound](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md) and do not assume a fixed rebasing.

After a deletion, each remaining outside word at distance five imposes the two exact requirements \(r\cdot x=0\), \(u\cdot x=1\) on the inserted column \(x\). At distance four one insertion cannot work; with two insertions both must contribute. With two insertions a distance-five word needs at least one contribution, which is checked by intersecting the masks of constraints each column misses. The degree bounds can only discard impossible banks; the rank upper bounds therefore exclude every possibility in these move families.

These exclusions do **not** decide unrestricted 26 or the elliptic BSD conjecture.

## Standalone replay

```js
const text=console.log;

const C=[274,417,262,280,288,448,128,9,18,40,80,37,75,98,196,81,46,5,2,152,160,132,17,332];
const P=[310,122,228,140,8,48,64,128,256,29,329,403,67,129,309,91,197,141,32,20,364,170,272,322,386,34];
const pc=new Uint8Array(16384);for(let i=1;i<pc.length;i++)pc[i]=1+pc[i&(i-1)];
const wt=x=>pc[x&16383]+pc[(x>>>14)&16383];
const U=Array.from({length:511},(_,i)=>i+1);
const rank=S=>{let b=[];for(let a of S){while(a&&b[31-Math.clz32(a)])a^=b[31-Math.clz32(a)];if(a)b[31-Math.clz32(a)]=a;}return b.filter(Boolean);};
function test(B,k){
const W=[0,...U.map(r=>B.reduce((q,c,i)=>q|(pc[r&c]%2<<i),0))];
const E=U.flatMap(r=>{
 if(wt(W[r])>9||wt(W[r])+k<7)return [];
 const need=[],must=[];
 for(const u of U)if(u!==r){const d=wt(W[u]&~W[r]);if(d<6-k)return [];if(d===5)need.push(u);if(d===4)must.push(u);}
 return [{r,need,must}];
});
const O=U.filter(x=>!B.includes(x)),T=E.map(({r,need,must})=>
 O.map(c=>{let m=0n;if(!(pc[r&c]&1)&&must.every(u=>pc[u&c]&1)){
 for(let j=0;j<need.length;j++)if(!(pc[need[j]&c]&1))m|=1n<<BigInt(j);
 return m;
 }else if(must.length)return -1n;
 else return (1n<<BigInt(need.length))-1n;
 }));
const H=Array(10).fill(0);
for(let i=0;i<O.length;i++)for(let j=k===1?i:i+1;j<(k===1?i+1:O.length);j++){
 const S=E.filter((_,r)=>T[r][i]>=0n&&(k===1?!T[r][i]:T[r][j]>=0n&&!(T[r][i]&T[r][j]))).map(x=>x.r);
 const R=rank(S);H[R.length]++;
 if(R.length===9){const N=[...B,O[i],...(k===2?[O[j]]:[])];
 const columns=N.map(x=>R.reduce((z,r,i)=>z|(pc[x&r]%2<<i),0));text({found:[O[i],O[j]],R,columns});return;
 }
}
text({base:B.length,k,H,E:E.length});
}
test(C,2);test(P.slice(2).concat(22),1);test(P.slice(2).concat(22).filter(x=>x!==197&&x!==228).concat(254),2);
const R=[3,11,37],shift=x=>((x<<1)&511)|(x>>8),orb=x=>{const a=[x];for(let t=shift(x);t!==x;t=shift(t))a.push(t);return a;};
const seen=new Set(),O=[];for(const u of U)if(!seen.has(u)){const L=orb(u);O.push(L);L.forEach(x=>seen.add(x));}
const F=O.map(L=>Array.from({length:255},(_,j)=>L.reduce((s,x)=>s+(!(x&1)&&pc[x&(2*j+2)]%2),0)));
const Q=[];function go(i,n,C,h){
 if(n===27){if(h.every(x=>x>=6))Q.push(C.flatMap(i=>O[i]));return;}
 for(let j=i;j<O.length;j++)if(n+O[j].length<=27)go(j+1,n+O[j].length,[...C,j],h.map((x,k)=>x+F[j][k]));
}go(0,0,[],Array(255).fill(0));if(Q.length!==12)throw Error("not 12");
const hist=Array(10).fill(0);let tested=0,valid=0,best=null;
for(let q=0;q<Q.length;q++){
 const B=Q[q], Ix=new Map(B.map((a,i)=>[a,i]));
 const W=[0,...U.map(r=>B.reduce((s,v,i)=>s|(pc[r&v]%2<<i),0))];
 const cap=U.map(r=>Uint8Array.from([0,...U],u=>wt(W[u]&~W[r])));
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
  let a=B[i],b=B[j],z=(1<<i)|(1<<j),a1=shift(a),b1=shift(b),ok=true;
  while(a1!==a||b1!==b){if(((1<<Ix.get(a1))|(1<<Ix.get(b1)))<z){ok=false;break;}a1=shift(a1);b1=shift(b1);}
  if(!ok)continue;tested++;
  const low=U.filter(u=>wt(W[u]&~z)<7);
  if(low.some(u=>wt(W[u]&~z)<6))continue;
  valid++;
  const allow=U.filter(x=>(!Ix.has(x)||(z>>Ix.get(x)&1))&&low.every(u=>pc[u&x]%2));
  const E=Array.from({length:512},()=>[]);
  for(const r of U){
   const rw=wt(W[r]&~z);if(rw<6||rw>9)continue;
   const T=[],S=z&~W[r];let good=true;
   for(const u of U)if(u!==r){const j=cap[r-1][u]-wt(W[u]&S); if(j<5){good=false;break;}if(j===5)T.push(u);}
   if(!good)continue;
   for(const x of allow)if((!T.length||(!(pc[x&r]&1)&&T.every(u=>pc[u&x]&1)))&&rw+(pc[x&r]&1)>=7&&rw+(pc[x&r]&1)<=9)E[x].push(r);
  }
  for(const x of allow){
   const L=rank(E[x]),n=L.length;hist[n]++;
   if(!best||n>best.n)best={q,del:[a,b],add:x,rows:L,n};
   if(n===9){text({found:best});throw Error("found");}
  }
 }
}
const out={tested,valid,hist,best};text(out);if(tested!==468||valid!==468||String(hist)!=="48630,80994,20334,2292,6,0,0,0,0,0")throw Error("trade counts");

```
