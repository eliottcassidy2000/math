# Four through eleven XOR sidecar reads on the width-52 clock

In [Littlewood's fixed one-lie model](https://github.com/eliottcassidy2000/math/blob/7b79ce55f6d7c294f42a7cd88bf50dcbf3b87833/research/littlewood-rule90-width52-xor-sidecar-one-lie.md), the exact budgets for h=4,5,…,11 XOR reports are **30,29,28,27,26,25,24,23 total reports**. This recovers the exponent mod 36 of an unknown late snapshot; every reported bit, whether physical or direct XOR, can lie. It is not an arithmetic test for a different Sierpiński cover.

## Lower bound

By [Weil's carrier calculation](https://github.com/eliottcassidy2000/math/blob/fb9fa02ce74e58380638ec6701ee49267b47b583/research/weil-rule90-width52-sharp-fault-spatial-read-budget.md), every nonzero word of the twelve-bit even bank, and every nonzero even-weight word of the thirteen-bit odd bank, occurs as a difference between two different phases. Each bank therefore needs to map its 12-dimensional difference space to a distance-three code. If m physical sites are read from that bank, the code length is m+h and 2^12(1+m+h)≤2^(m+h). In particular m+h≥17 in each bank separately. Hence total reports ≥34−h.

## Sharpness

For h=4, use 11 single-copy even columns with the distinct labels of weight at least two and double the last even column. Use 13 single-copy odd columns with distinct labels. All singleton and pair constraints hold; differences with at least three logical nonzeros already have distance at least three.

For h=5, read every even logical position and omit one odd position whose label is zero. Assign 24 distinct five-bit labels of weight at least two to the 24 retained positions. Odd parity determines the omitted bit in every difference. A difference with one retained position has at least two sidecar discrepancies, and two retained positions have at least one. This even separates the whole 24-dimensional linear span.

For h=6,…,11 put L=17−h. Read L physical sites in each bank, one copy per logical position. In the odd bank retain first the six logical indices 1,3,5,7,9,11 (zero-based in representatives 1,3,…,25), then arbitrary others if required. **Every actual nonzero odd snapshot touches these six sites**, verified by the exact orbit below; in fact this is the unique common six-site information set of the two odd time classes. This is not the statement that every nonzero odd *difference* touches them.

Choose a linear map P:F₂^h→F₂^5 whose h columns are the five unit vectors plus h−5 distinct vectors of weight at least two. Its kernel U has dimension h−5 and distance ≥3. Give the h−5 unread even positions a basis of U as labels. Give the h−4 unread odd positions that same basis plus one zero; odd parity makes the sidecar injective on each bank's unread-only difference subspace. For the 2L retained positions, use distinct nonzero P-syndromes avoiding all h columns of P. There are 31−h available, at least 2L. Choose representatives through the first five unit columns.

If a distinguishing difference has one or two retained positions, the syndrome is neither zero nor a single coordinate in the one-position case, and nonzero in the two-position case. Thus those differences have distance ≥3. If there are no retained positions, a pure-bank difference has a nonzero word of U. A mixed difference cannot occur: it would contain an actual odd snapshot, which touches one of the six retained odd sites. This is the step that allows the two banks to share the **same** hidden subspace, even though that choice would fail to protect their full joint linear span.

The construction does not concern more than eleven XOR reports, adaptive queries, arbitrary initial states, or whole-probe loss. It extends the observed-phase sidecar budget, not the arbitrary-state two-track result. Both are independent of the finite prime-cover tests and the original prime-2 Gilbreath wall.

## Replay

Verify the chosen common odd information set and compare all 30,870 different-phase snapshot pairs for each bank:

```js
const N=52n, M=(1n<<N)-1n, rot=(a,k)=>((a<<k)|(a>>(N-k)))&M;
const W=[];let x=1n;for(let t=0;t<254;t++){if(t>=2)W.push(x);x=rot(x,1n)^rot(x,51n);}
const even=[4,8,12,16,20,24,2,6,10,14,18,22], odd=Array.from({length:13},(_,i)=>2*i+1);
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const wt=x=>pc(BigInt(x));
for(const h of [4,5]){
 let m,c;
 if(h===4){const q=Array.from({length:16},(_,i)=>i).filter(i=>wt(i)>=2);m=[...Array(11).fill(1),2,...Array(13).fill(1)];c=[...q,1,...Array.from({length:13},(_,i)=>i)];}
 if(h===5){const q=Array.from({length:32},(_,i)=>i).filter(i=>wt(i)>=2).slice(0,24);m=[...Array(12).fill(1),0,...Array(12).fill(1)];c=[...q.slice(0,12),0,...q.slice(12)];}
 if(h===6){const q=Array.from({length:32},(_,i)=>i).filter(i=>wt(i)>=2&&wt(i)<=4).slice(0,23);m=[0,...Array(11).fill(1),0,...Array(12).fill(1)];c=[63,...q.slice(0,11),0,...q.slice(11)];}
 const p=[...even,...odd];
 const report=x=>{let r=0n,cx=0;for(let j=0;j<25;j++)if((x>>BigInt(p[j]))&1n){cx^=c[j];for(let j2=0;j2<m[j];j2++)r|=1n<<BigInt(j+25*j2);}return r|(BigInt(cx)<<50n);};
 const V=W.map(report);let d=Infinity;
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if((i-j)%36)d=Math.min(d,pc(V[i]^V[j]));
 if(d!==3)throw Error([h,d]);console.log([h,m.reduce((a,b)=>a+b,h),d]);
}
```

```js
const N=52n, M=(1n<<N)-1n, rot=(a,k)=>((a<<k)|(a>>(N-k)))&M;
const W=[];let x=1n;for(let t=0;t<254;t++){if(t>=2)W.push(x);x=rot(x,1n)^rot(x,51n);}
const even=[4,8,12,16,20,24,2,6,10,14,18,22], odd=Array.from({length:13},(_,i)=>2*i+1);
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const wt=x=>pc(BigInt(x));
const oddStates=W.filter((_,i)=>i%2===1);
const any=(x,keep)=>odd.some((p,i)=>((keep>>i)&1)&&((x>>BigInt(p))&1n));
const common=Array.from({length:8192},(_,k)=>k).filter(k=>wt(k)===6&&oddStates.every(x=>any(x,k)));
if(common.join()!=="2730")throw Error(common);
for(let h=6;h<=11;h++){
 const H=h-5,L=17-h;
 const extra=Array.from({length:31},(_,i)=>i+1).filter(i=>wt(i)>=2).slice(0,H);
 const parity=[1,2,4,8,16,...extra];
 const U=extra.map((s,i)=>s|(1<<(i+5)));
 const clean=Array.from({length:31},(_,i)=>i+1).filter(s=>!parity.includes(s)).slice(0,2*L);
 const oddKeep=[1,3,5,7,9,11,0,2,4,6,8,10,12].slice(0,L);
 const m=[],c=[];
 for(let i=0;i<12;i++){m[i]=Number(i<L);c[i]=i<L?clean[i]:U[i-L];}
 let a=0,b=0;for(let i=0;i<13;i++){m[12+i]=Number(oddKeep.includes(i));c[12+i]=m[12+i]?clean[L+a++]:[0,...U][b++];}
 const p=[...even,...odd], coord=(x,j)=>(x>>BigInt(p[j]))&1n;
 const report=x=>{let r=0n,cx=0;for(let j=0;j<25;j++)if(coord(x,j)){cx^=c[j];if(m[j])r|=1n<<BigInt(j);}return r|(BigInt(cx)<<25n);};
 const V=W.map(report);let d=Infinity;
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if((i-j)%36)d=Math.min(d,pc(V[i]^V[j]));
 if(d!==3)throw Error([h,d]);
 console.log([h,2*L+h,d]);}
```
