# Adding gap 18 moves the first finite wheel from 11 to 13

In the cap-seven alphabet {2,6,10,14}, the [first cumulative odd-prime wheel with no directed cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/2be7471719fa8832df3dd094f4ea4321d2612a4a/abstract-concepts/gauss-periodic-wheel-directed-cycle-test.md) ends at 11. Adding gap 18 changes both the wheel graph and the absolute-difference dynamics. They have different thresholds.

| Last prime in cumulative wheel | Longest path for {2,6,10,14,18} |
|---|---:|
| 11 | Unbounded: a directed cycle exists |
| 13 | 945 |
| 17 | 639 |
| 19 | 479 |
| 23 | 367 |

These maxima are for the listed wheel, not for full admissibility. The last row gives an unconditional run ceiling for actual starts above 23: translate the omitted classes to the standard half-index wheel as in the cap-seven proof. Directly checking the first 23+368·18 integers handles the smaller starts, so 367 is unconditional at all starts. By contrast the direct scan through 50 million starts reaches only 14 gaps, including a run beginning at 521 that uses gap 18.

Use half-index j at the odd position 2j+1. The allowed edges add 1,3,5,7,9. A cycle on the wheel through 11 is given in the replay: starting at 1154, it takes 309 steps to advance a whole period of 1155. Adding 13 leaves 5,760 vertices and topological deletion processes them all, counting the longest path exactly. Through 19, nine successive blocked indices 1 through 9 cut the periodic line, so the wheel through 23 is the 23 translates of the base component window. The longest-path recurrence then needs only the last nine half-indices. This is the directed version of the old [marked circular order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md): projecting to a circle can retain winding until a finite local obstruction kills every directed cycle.

## The hottest cells still die at depth four

The [cap-seven integer Rule 90 result](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) does not survive gap 18: [actual gap words can still have an 8 at depth eight](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md). Nevertheless **no cell is 16 at depth four or later** on an actual capped run starting above 5. All entries after the first row are multiples of four and at most 16. A depth-four entry depends on exactly five input gaps. Of the 3,125 words on this alphabet, only 16 give a depth-four 16; of these only two avoid filling the wheel mod 3: `2,18,18,18,18` and its reversal. Both fill all five classes mod 5. Thus at depth four every entry belongs to {0,4,8,12}, a set closed under absolute difference. This is sharp: the actual run of four gaps 18,18,18,2 starting at **74453** gives a 16 at depth three. For comparison, a **12** still occurs at depth six in the actual word 10,18,6,18,2,18,18 starting at **1393069**. The 50-million-start scan finds no later 12, but that is not an unconditional ceiling on 12: admissible five-alphabet words already give 12 at depth ten. A [separate exact hot-word certificate](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md) eliminates 12 by depth 32 and supplies admissible depth-31 witnesses. These are interior results, not the prime-2 boundary.

## Replay

```js
const G=[1,3,5,7,9], primes=[3,5,7,11,13,17,19];
let M=1,rec=[];
for(const q of primes){
 M*=q;const P=primes.filter(p=>p<=q),A=new Uint8Array(M).fill(1);
 for(const p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
 const indeg=new Uint8Array(M),d=new Int16Array(M),U=new Int32Array(M),pre=new Int32Array(M).fill(-1);let allowed=0,v=0,end=0;
 for(let j=0;j<M;j++)if(A[j]){allowed++;for(const h of G)indeg[j]+=A[(j-h+M*10)%M];if(indeg[j]===0)U[v++]=j;}
 let max=0;
 for(let i=0;i<v;i++){let j=U[i];for(const h of G){const k=(j+h)%M;if(A[k]){if(d[k]<1+d[j]){d[k]=1+d[j];pre[k]=j;if(d[k]>max){max=d[k];end=k;}}if(--indeg[k]===0)U[v++]=k;}}}
 rec.push({q,M,allowed,processed:v,len:v===allowed?max:null});
 if(q===19){
   let best=0,bphase=[],out=null;const R=new Int16Array(M);
   for(let r=0;r<23;r++){
    R.fill(-1);let m=0,j=10,k=(10+r*M)%23,e=0;
    for(let i=0;i<M;i++){
     if(A[j]&&k!==11){let t=0;for(const h of G)if(i>=h&&R[i-h]>=0)t=Math.max(t,R[i-h]+1);R[i]=t;if(t>m){m=t;e=i;}}
     if(++j===M)j=0;if(++k===23)k=0;
    }
    bphase.push(m);
    if(m>best){best=m;let x=e,word=[];while(R[x]){const h=G.find(h=>x>=h&&R[x-h]===R[x]-1);word.push(h);x-=h;}out=word.reverse();}
   }
   rec.push({q:23,bphase,best,out});
 }
}
const cycle=[9,3,3,1,5,3,3,3,1,5,1,5,9,3,3,9,3,1,5,1,3,5,3,3,1,5,3,7,5,3,3,3,1,5,3,3,3,1,5,1,5,9,3,7,3,5,3,3,1,3,5,3,3,1,5,1,3,5,1,5,3,3,9,9,1,5,1,5,9,3,7,5,3,3,3,1,3,5,3,3,1,5,3,1,5,1,5,3,3,3,1,3,5,3,3,1,5,1,5,9,1,9,5,3,3,7,5,1,5,1,5,3,1,5,1,5,3,7,5,3,3,3,1,9,9,5,7,5,3,3,3,1,3,5,3,3,1,5,3,1,5,1,5,1,5,3,1,5,3,3,9,1,3,9,5,7,5,3,7,3,5,3,3,1,5,3,1,5,1,5,3,3,3,1,5,3,3,3,1,3,3,5,9,3,7,9,5,1,3,5,3,9,3,1,5,1,5,3,3,3,1,5,3,7,5,1,5,9,3,7,5,3,3,3,1,3,5,3,3,1,3,5,1,5,1,5,3,3,3,1,5,1,5,3,1,5,1,5,9,3,7,5,3,3,3,9,7,5,3,1,5,1,5,3,3,3,1,5,3,3,3,1,5,1,5,7,5,7,5,3,3,3,1,3,3,5,3,1,5,3,1,5,9,1,5,1,5,3,3,3,1,5,1,5,9,3,7,5,3,3,3,1,3,5,3,3,1,5,9];
let x=1154;
for(const h of cycle){if(![1,3,5,7,9].includes(h)||[3,5,7,11].some(p=>(2*x+1)%p===0))throw Error("cycle");x+=h;}
if(x!==1154+1155||JSON.stringify(rec.filter(x=>x.q>=11).map(x=>x.len??x.best??null))!=="[null,945,639,479,367]")throw Error("wheel");
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const reduce=w=>{while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0];};
for(const [start,G,y] of [[74453,[18,18,18,2],16],[1393069,[10,18,6,18,2,18,18],12]]){
 let p=start;if(!prime(p))throw Error("start");
 for(const g of G){for(let j=1;j<g;j++)if(prime(p+j))throw Error("intervening prime");p+=g;if(!prime(p))throw Error("end");}if(reduce(G)!==y)throw Error("depth");
}
const alphabet=[2,6,10,14,18], hot=[];
function words(w){if(w.length<5){for(const g of alphabet)words([...w,g]);return;}
 if(reduce(w)!==16)return;let s=0,L=[0];for(const g of w)L.push(s+=g);
 if(new Set(L.map(x=>x%3)).size<3){if(new Set(L.map(x=>x%5)).size<5)throw Error("hot survivor");hot.push(w);}
}
words([]);if(hot.length!==2)throw Error("mod-three survivors");
```

The finite actual search may be reproduced with:

```js
const N=50000000,B=N+10000,C=new Uint8Array(B+1),G=new Set([2,6,10,14,18]);for(let p=2;p*p<=B;p++)if(!C[p])for(let i=p*p;i<=B;i+=p)C[i]=1;
let a=3,s=3,w=[],best={len:0,depth:0,heat:0},by={};
function take(){
 if(!w.length)return;
 if(s<=N){
  if(w.length>best.len){best.len=w.length;best.run=[s,[...w]];}
  let t=[...w],d=0;
  while(t.length>1){
   d++;t=t.slice(1).map((b,i)=>Math.abs(b-t[i]));
   for(let j=0;j<t.length;j++)if(t[j]>4&&(by[t[j]]??0)<d){by[t[j]]=d;best["heat"+t[j]]=[s+w.slice(0,j).reduce((a,b)=>a+b,0),w.slice(j,j+d+1)];}
  }
 }
 w=[];
}
for(let p=5;p<=B;p+=2)if(!C[p]){if(G.has(p-a)){if(!w.length)s=a;w.push(p-a);}else take();a=p;}take();

if(best.len!==14||by[8]!==8||by[12]!==6||by[16]!==3)throw Error("finite record");
```
