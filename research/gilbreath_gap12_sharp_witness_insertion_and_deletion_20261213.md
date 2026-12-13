# Inserting or deleting labels in the named sharp gap-12 witness

**Finite, exact, named-witness result.** Use [Nemenyi’s 69-point residue-sharp example](https://github.com/eliottcassidy2000/math/blob/313252f6e6cad605e7ac7b0ac57d9eeeaaec79d0/05-knowledge/results/nemenyi_gilbreath_gap12_sharp_binary_depth68_20261212.md), whose 68 half-gaps span 536 in raw coordinates and have apex 2 at depth 67. The top-row half-gaps here are plain half-gaps, not shifted ones; their positive-depth differences are identical. This is not a classification of all sharp words or proof of actual prime occurrence.

1. **Any nonempty admissible insertion inside this span destroys the last high apex.** There are exactly 3,801,088 admissible supersets including the original, containing 44,892,160 contiguous 69-point windows counted with multiplicity. Only the unmodified witness has a height-2 apex there. This applies if all 69 positions actually are primes at an odd start above 91, even if other primes lie between them. It concerns windows wholly within the given span. The reflected witness follows by reversal.
2. **Any nonempty interior deletion preserving raw-gap cap 12 gives binary by depth 62 within the span, and the residue-model cutoff is sharp for such deletions.** The endpoints are kept. There are 27,647 gap-preserving nonempty deletion sets; admissibility is inherited from the original. Removing just offset 42 leaves the subwindow from 44 to 536 with apex 2 at depth 61. Every full-span apex after a single permitted deletion is already binary (15 zeros, two ones), even though a shorter inner cone can still be tall.

## Why the enumeration covers all cases

For an insertion, all positions have even offsets from the odd start. Reject any offset whose single insertion covers a whole residue wheel: adding more labels cannot repair it. The surviving menu has 22 entries:
`20,60,72,84,90,110,116,146,156,170,200,222,272,296,302,324,356,366,390,456,470,510`.
The union has 91 labels; primes beyond 91 cannot be covered. At every prime through 91 except 41 the union still misses a class. At 41 the baseline is missing 5,23,28,37; they are hit respectively by 456,146, either 110 or 356, and 324. This is the only forbidden combination. The count by number of insertions is `(1+z)^22 − (2z^4+z^5)(1+z)^17`. Insertions only split old gaps.

For an interior deletion, removing one site can only preserve the cap if the span between its original neighbors is at most 12; adding more deletions cannot rescue a larger gap. This leaves 17 eligible sites. Enumerate their subsets and check the remaining actual gaps. No modulus needs to be rechecked after deletions.

For either check use [the gap-cap-12 depth-51 cap-two theorem](https://github.com/eliottcassidy2000/math/blob/1ce208baf549cc5cd2fd2c3bd235794d5870cdc0/research/gilbreath_gap_twelve_height_three_sharp_third_drop_20261213.md). If a later cone reaches 2, every leaf of its row-51 ancestor interval must be even, by maximum rigidity. On the top half-offset tape b, the row-51 parity tape is (1+S)^52 b. Apply shifts 32,16,4 in succession. At depth 67, keep only starts with 17 zero parity cells. For deletions, each zero run in the row-51 parity tape bounds the candidate apex depth by 50 plus its length. Replay literal differences on the corresponding retained windows. A dynamic threshold can skip depths at or below the largest height-2 depth already found. This gives an exact maximum, not a classification of equal-depth witnesses.

## Replay (JavaScript)

The insertion audit uses the method of [Littlewood’s earlier gap-16 insertion audit](https://github.com/eliottcassidy2000/math/commit/b7aeaa9cbc89f0e67dd8633fc1fd254ce72c34db). The following separate replay implements both comparisons. This calculation acts only on residue-admissible integer words and never assumes Dickson.

```js
const digits="34635154663236364656121656433534326153346234365664545456162151563421";
const w=[0];for(const x of digits)w.push(w.at(-1)+2*Number(x));
const ps=[];for(let p=2;p<=91;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const assert=(b,s)=>{if(!b)throw Error(s)};
const admissible=A=>ps.every(p=>new Set(A.map(x=>x%p)).size<p);
const baseline=new Set(w), menu=[];
for(let i=2;i<w.at(-1);i+=2)if(!baseline.has(i)&&admissible(w.concat(i)))menu.push(i);
const union=w.concat(menu).sort((a,b)=>a-b);
assert(menu.length===22&&ps.filter(p=>new Set(union.map(x=>x%p)).size===p).join()==="41","menu");
const holes=Array.from({length:41},(_,i)=>i).filter(i=>!w.some(x=>x%41===i));
assert(holes.map(i=>menu.filter(x=>x%41===i).join(",")).join(";")==="456;146;110,356;324","veto");
function apex(v,j,D){
 const a=new Int8Array(D+1);
 for(let i=0;i<=D;i++)a[i]=(v[j+i+1]-v[j+i])/2;
 for(let d=D;d>0;d--)for(let i=0;i<d;i++)a[i]=Math.abs(a[i]-a[i+1]);
 return a[0];
}
function parity(L,M,H){
 L^=M;M^=H;
 L^=(L>>>16)|(M<<16);M^=(M>>>16)|(H<<16);H^=H>>>16;
 return [(L^((L>>>4)|(M<<28))),(M^((M>>>4)|(H<<28)))];
}
const v=new Int16Array(100);
function check(base,option,add){
 const f=base.map(x=>{const i=option.indexOf(x);return i<0?0:1<<i;});
 const select=xs=>xs.reduce((b,x)=>b|(1<<option.indexOf(x)),0);
 const mandatory=add?select([146,324,456]):0, double=add?select([110,356]):0;
 let count=0,windows=0,pass=0,ap2=0,best=50,witness=null;
 for(let s=add?0:1;s<1<<option.length;s++){
  if(add&&(s&mandatory)===mandatory&&(s&double))continue;
  let n=0,L=0,M=0,H=0,ok=true;
  for(let i=0;i<base.length;i++){
   if(f[i]&&(add?!(s&f[i]):(s&f[i])))continue;
   const x=base[i];if(n&&x-v[n-1]>12){ok=false;break;}
   v[n]=x;
   if((x>>1)&1){if(n<32)L|=1<<n;else if(n<64)M|=1<<(n-32);else H|=1<<(n-64);}
   n++;
  }
  if(!ok)continue;count++;
  [L,M]=parity(L,M,H);
  if(add){
   windows+=n-68;
   for(let i=0;i<n-68;i++)if((((L>>>i)|(i?M<<(32-i):0))&131071)===0){
    pass++;if(apex(v,i,67)===2){ap2++;assert(s===0,"added height two");}
   }
  }else{
   const r=n-52;
   for(let i=0;i<r;){
    if((L>>>i)&1){i++;continue;}
    let j=i+1;while(j<r&&!((L>>>j)&1))j++;
    for(let D=50+j-i;D>best;D--)for(let k=i;k+D-50<=j;k++)if(apex(v,k,D)===2){
     best=D;witness=option.filter((_,b)=>(s>>b)&1).concat([v[k],v[k+D+1]]);break;
    }
    i=j;
   }
  }
 }
 return {count,windows,pass,ap2,best,witness};
}
assert(w.length===69&&w.at(-1)===536&&apex(w,0,67)===2&&admissible(w),"baseline");
const a=check(union,menu,true);
assert([a.count,a.windows,a.pass,a.ap2].join()==="3801088,44892160,819,1","insertions");
const remove=w.filter((x,i)=>i&&i<w.length-1&&w[i+1]-w[i-1]<=12);
const b=check(w,remove,false);
assert(remove.length===17&&b.count===27647&&b.best===61&&b.witness.join()==="42,44,536","deletions");
console.log(a,b);
```
