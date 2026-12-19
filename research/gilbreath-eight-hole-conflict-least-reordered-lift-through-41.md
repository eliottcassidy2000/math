# Reordering the same five blocks shortens the eight-hole witness

Keep [the same named eight-hole obstruction mod 97](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md). As in [Riemann's shorter lift](https://github.com/eliottcassidy2000/math/blob/2e8f0a4659dcfb5b0ca42bf920eec70616941785/research/riemann-gilbreath-eight-hole-conflict-shorter-lift.md), fix the old starts modulo every prime through 41 and the new digits modulo 97. Instead of preserving the left-to-right order of the labeled blocks, allow them to change places, while keeping the first A at zero. The **least spread in that residue family** is **2,898,900,529,846,303,108**, down about 24% from the ordered witness at 3,797,961,833,272,989,508. In increasing start order the tapes are A,A,c,C,C.

| Original block label | Tape | Start |
|---:|:---|---:|
|1|A|0|
|2|c|2,225,288,773,468,067,676|
|3|A|1,196,314,662,884,441,100|
|4|C|2,898,900,529,846,303,108|
|5|C|2,292,835,779,603,881,638|

Each labeled block stays unchanged, including the named local holes. The full eight occupy the missing classes mod 97 one each. At every other relevant prime their union with the marks misses at least one class. Thus every seven-hole subset is admissible. This is neither a global minimum over other residue families nor evidence of actual marked-prime occurrences.

## Completeness

The mod-41-prefix plus mod-97 product is 29,512,275,562,139,370. After choosing the least nonnegative residue for each start, every possible lift adds a nonnegative multiple of this product. With the known ordered witness as an initial upper bound, the first 130 values for each moving block cover every candidate that can improve the bound. Matching the old tuple at the fixed primes retains admissibility there; direct residue-mask union checks the remaining primes up to 243, other than the intended obstruction at 97. A partial union that fills a wheel is never repaired by adding blocks. The replay also checks the final offsets separately against every prime and every one-hole deletion.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const P0=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
function compact(X,P,M,N){
 const T=[0,5,0,2,2], h=[0,2346030053736,2626695451380,4018959046228,5793662827078], s=[0,56,22,8,64], J=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
 const Y=T.map((j,i)=>[...X[j],...J.filter(z=>z[0]===i+1).map(z=>z[1])]);
 const L=M*97n;const eff=P.filter(p=>p!==97&&p<=243&&M%BigInt(p)!==0n);
 const F=eff.map(p=>(1n<<BigInt(p))-1n);
 const C=Y.map((ys,i)=>eff.map(p=>Array.from({length:p},(_,r)=>ys.reduce((u,x)=>u|1n<<BigInt((x+r)%p),0n))));
 const D=h.map((x,i)=>{const b=BigInt(x)%M;for(let j=0n;j<97n;j++)if((b+j*M)%97n===BigInt(s[i]))return b+j*M;});
 const sets=D.map((x,i)=>i?Array.from({length:N},(_,k)=>x+BigInt(k)*L).filter(x=>x>300n):[0n]);
 const m=sets.map((as,i)=>as.map(a=>C[i].map((V,j)=>V[Number(a%BigInt(eff[j]))])));
 const mask=(a,b)=>{let d=[];for(let j=0;j<F.length;j++){const z=a[j]|b[j];if(z===F[j])return null;d.push(z);}return d;};

 let best=3797961833272989508n, result=[], checked=0;
 for(let l=0;l<sets[4].length;l++){
  const d=sets[4][l];if(d>=best)break;
  const B=mask(m[0][0],m[4][l]);if(!B)continue;
  for(let i=0;i<sets[1].length&&sets[1][i]<best;i++){
   const H=mask(B,m[1][i]);if(!H)continue;
   for(let j=0;j<sets[2].length&&sets[2][j]<best;j++){
    const K=mask(H,m[2][j]);if(!K)continue;
    for(let k=0;k<sets[3].length&&sets[3][k]<best;k++){
      checked++;
      if(mask(K,m[3][k])){const h=[0n,sets[1][i],sets[2][j],sets[3][k],d];best=h.reduce((a,b)=>a>b?a:b);result=h;break;}
    }
   }
  }
 }
 return {M,L,D,best,result,checked};
}
const r=compact(X,P0,304250263527210n,130);
if(r.best!==2898900529846303108n||String(r.result)!=="0,2225288773468067676,1196314662884441100,2898900529846303108,2292835779603881638")
 throw Error("minimum");
if(r.D.some((x,i)=>i&&r.D.slice(0,i).some(y=>{const d=x>y?x-y:y-x;return d<300n||r.L-d<300n;})))
 throw Error("disjointness in the residue family");

const T=[0,5,0,2,2], h=[0n,2346030053736n,2626695451380n,4018959046228n,5793662827078n];
const s=[0,56,22,8,64], J=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const Q=P.filter(p=>p!==97).reduce((m,p)=>m*BigInt(p),1n);
const z=[0n,2225288773468067676n,1196314662884441100n,2898900529846303108n,2292835779603881638n];
const A=T.flatMap((t,i)=>X[t].map(x=>z[i]+BigInt(x)));
const W=J.map(([i,x])=>{
 const tape=X[T[i-1]];
 if(x<=0||x>=tape.at(-1)||tape.includes(x))throw Error("not an internal hole");
 return z[i-1]+BigInt(x);
});
if(A.length!==235||W.length!==8||new Set([...A,...W]).size!==243||(()=>{const a=z.slice().sort((u,v)=>u<v?-1:u>v?1:0);return a.some((x,i)=>i>0&&x-a[i-1]<300n);})())throw Error("offsets");
if(String(z.map(x=>Number(x%97n)))!==String(s))throw Error("target shifts");
const missing=(A,p)=>{
 const q=BigInt(p), covered=new Set(A.map(x=>Number(x%q)));
 return Array.from({length:p},(_,i)=>i).filter(r=>!covered.has(r));
};
if(String(missing(A,97))!=="20,47,53,65,70,79,85,87")throw Error("mark wheel");
if(String(W.map(x=>Number(x%97n)))!=="20,47,53,65,70,79,85,87")throw Error("hole wheel");
for(const p of P){
 if(!missing(A,p).length)throw Error("marks not admissible");
 if(p!==97&&!missing([...A,...W],p).length)throw Error("other bad prime");
 for(let i=0;i<8;i++)if(!missing([...A,...W.filter((_,j)=>j!==i)],p).length)throw Error("proper subset");
}

```
