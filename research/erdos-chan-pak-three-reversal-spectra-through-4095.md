# Four backward arcs cover all odd primes through 1023 except seven

**FINITE-EXACT**, with an all-size exclusion for each target in the finite interval. This continues the [sparse counter](erdos-chan-pak-113-and-193-sevenfold-witnesses-sparse-count.md) and [compression theorem](gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md), not the unrestricted Chan–Pak conjecture.

Among the odd primes through 1023, exactly twelve have minimum feedback-arc number **four**:
```
113, 347, 373, 433, 463, 523, 619, 859, 907, 919, 967, 971.
```
Every other odd prime in that interval except 7 is realized with at most three backward arcs. The count 7 remains the known exceptional target: the [strong-order bound and exact small census](erdos-chan-pak-mirror-cycle-orbits-mod-sixteen.md) give the size reduction, and the general four-vertex check is immediate from the four tournament types (counts 1,3,3,5). The classification here does not use an assumption about unrestricted prime coverage.

| Threshold | Distinct odd counts at most three reversals | Odd primes covered |
| ---: | ---: | ---: |
| 255 | 124 | 51 / 53 |
| 511 | 247 | 90 / 96 |
| 1023 | 485 | 158 / 171 |
| 2047 | 917 | 273 / 308 |
| 4095 | 1633 | 444 / 563 |

There are 75 exact prime pairs p,7p in the at-most-three grammar with 7p≤4095. The sevenfold companions 791 and 1351 each need exactly **three** backward arcs globally, despite the denser shell constructions. Reverse (0,6),(0,9),(4,8) on ten vertices for 791, or (0,6),(2,6),(6,12) on thirteen for 1351. Thus the global minimum reversal budgets on the two sides are (4,3) for 113/791 and (2,3) for 193/1351.

## Why this has no hidden vertex cutoff

After singleton-component deletion, a realization of H≤4095 with k≤3 has at most 2k+floor(log2 H)≤17 vertices. In the restricted order both extremes must touch a reversed edge unless the board is empty: an unmarked extreme would be a source or sink. We therefore skip unattached extremes. After computing H, we discard boards not meeting H≥2^(n−2k); this does not discard any compressed witness by the same theorem. Counts are evaluated by split-at-jump inclusion–exclusion; the twelve four-edge positive witnesses are checked independently by ordinary Hamilton-path subset DP. The script scans 131,273 candidate descriptions before the count-based filter. The script prints the fixed four-edge witnesses and the exact paired-prime list.

Node replay:

```js
function h(n, flips){
 const N=1<<n,d=new Int32Array(N*n),A=new Int32Array(n);
 for(let i=0;i<n;i++)A[i]=(N-1)^((1<<(i+1))-1);
 for(const [i,j] of flips){A[i]^=1<<j;A[j]^=1<<i;}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){
  const i=31-Math.clz32(z&-z),f=d[s*n+i];
  if(f) for(let v=A[i]&~s;v;v&=v-1){const b=v&-v,j=31-Math.clz32(b);d[(s|b)*n+j]+=f;}
 }
 return d.slice((N-1)*n).reduce((a,b)=>a+b);
}
function sparse(n,E){
 const k=E.length,U=(1<<k)-1;
 let H=0;
 function jumps(word,used){
  const m=word.length+1, lo=Array(m).fill(0),hi=Array(m).fill(n-1), f=Array(n).fill(-1),ban=Array(m).fill(0);
  function put(x,b){if(f[x]>=0&&f[x]!==b)return false;f[x]=b;return true;}
  for(let t=0;t<word.length;t++){
   const [a,b]=E[word[t]];
   if(!put(b,t)||!put(a,t+1))return;
   hi[t]=b;lo[t+1]=a;
  }
  if(lo.some((a,j)=>a>hi[j]))return;
  function ie(r,sign){
   if(!r){
    let w=1;
    for(let x=0;x<n;x++){
     if(f[x]>=0){const b=f[x];if(x<lo[b]||x>hi[b]||ban[b]>>x&1)return;continue;}
     let z=0;for(let b=0;b<m;b++)if(x>=lo[b]&&x<=hi[b]&&!(ban[b]>>x&1))z++;
     if(!z)return;w*=z;
    }
    H+=sign*w;return;
   }
   const bit=r&-r, i=31-Math.clz32(bit),rest=r^bit,[a,b]=E[i];
   ie(rest,sign);
   const x=f[a], y=f[b];
   for(let j=0;j<m;j++)if((x<0||x===j)&&(y<0||y===j)&&a>=lo[j]&&b<=hi[j]){
    const z=ban[j]; f[a]=f[b]=j;ban[j]|=((1<<b)-1)^((1<<(a+1))-1);
    ie(rest,-sign);
    f[a]=x;f[b]=y;ban[j]=z;
   }
  }
  ie(U^used,1);
 }
 function go(L,used){
  jumps(L,used);
  for(let i=0;i<k;i++)if(!(used>>i&1)){L.push(i);go(L,used|1<<i);L.pop();}
 }
 go([],0);return H;
}
function scan(n,k,visit){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 function go(j,L){if(L.length===k){visit(L);return;}
  for(let i=j;i<=E.length-k+L.length;i++){L.push(E[i]);go(i+1,L);L.pop();}
 }
 go(0,[]);
}
const cap=4095, M=new Map(),sizes=new Map();
let count=0;
for(let n=1;n<=6+Math.floor(Math.log2(cap));n++)for(let k=0;k<=3;k++)scan(n,k,E=>{
 if(k && (E.every(e=>e[0]!==0)||E.every(e=>e[1]!==n-1)))return;
 const h=sparse(n,E);count++;
 if(h>cap||h<2**Math.max(0,n-2*k))return;
 if(!M.has(h)||k<M.get(h)[0])M.set(h,[k,n,E.slice()]);
 if(!sizes.has(h))sizes.set(h,Array(4).fill(null));
 if(sizes.get(h)[k]===null)sizes.get(h)[k]=n;
});
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const totals=[];
for(let X of [255,511,1023,2047,4095]){
 const ps=Array.from({length:X},(_,i)=>i+1).filter(t=>t%2&&prime(t));
 const missing=ps.filter(t=>!M.has(t));
 totals.push([X,[...M.keys()].filter(t=>t<=X).length,ps.length,missing.length,missing.slice(0,30)]);
}
if(count!==131273 || String(totals.map(x=>x.slice(0,4)))!=="255,124,53,2,511,247,96,6,1023,485,171,13,2047,917,308,35,4095,1633,563,119")throw Error("census");
if(String(totals[2][4])!=="7,113,347,373,433,463,523,619,859,907,919,967,971")throw Error("frontier");
const pairs=[...M.keys()].filter(p=>p%2&&prime(p)&&M.has(7*p));
if(pairs.length!==75 || M.get(791)?.[0]!==3 || M.get(1351)?.[0]!==3)throw Error("pairs");
const witnesses=[[113,7,[[0,3],[0,5],[1,6],[2,5]]],[347,8,[[0,5],[0,6],[0,7],[1,7]]],[433,8,[[0,6],[0,7],[1,7],[2,5]]],[523,9,[[0,2],[0,5],[2,7],[3,8]]],[463,9,[[0,2],[0,6],[1,8],[3,8]]],[373,9,[[0,3],[0,4],[0,8],[3,7]]],[619,9,[[0,3],[0,8],[2,7],[3,7]]],[907,9,[[0,4],[0,5],[1,7],[2,8]]],[859,9,[[0,4],[1,7],[2,8],[4,6]]],[967,9,[[0,6],[1,4],[1,7],[2,8]]],[971,10,[[0,2],[0,7],[3,9],[4,8]]],[919,10,[[0,3],[0,4],[1,9],[5,8]]]];
for(const [t,n,E] of witnesses)if(M.has(t)||h(n,E)!==t)throw Error("four-reversal witness");
if(String(witnesses.map(r=>r[0]).sort((a,b)=>a-b))!==String(totals[2][4].slice(1)))throw Error("witness coverage");
console.log({totals,pairs:pairs.sort((a,b)=>a-b),witnesses});

```
