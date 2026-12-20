# The 11,520 fixed 19-guard sign-lock classes avoid additive prime powers

[Euclid's two-probe test for the 18-guard closure](https://github.com/eliottcassidy2000/math/blob/000ca3ec7ccba4e582cea9e00139d7792b772082/research/euclid-brier18-dihedral-prime-power-two-probe.md) extends to the entire fixed 19-guard sign-lock closure. For every positive coefficient k in all **11,520** classes, neither |k−2^n| nor k+2^n can be a prime power for n≥1. Since the [multiplicative rays were already certified](https://github.com/eliottcassidy2000/math/blob/6c874f17619279f256bc6f68e4e11c79d1219fd3/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md#stronger-statement-on-the-multiplicative-rays), this closes all four rays for that closure. It does not assert the same for all period-240 phase assignments.

## Shared exponent test

At least one named prime divides each ray value, because the additive incidence is the reversed exponent incidence of the multiplicative cover. At a doubly guarded phase there cannot be a prime power. Otherwise q, the sole guard, is the only possible base. For any other small guard p, the residue of the candidate signed value must lie among the powers of q modulo p. If it does, the exponent is fixed modulo ordₚ(q). Two such readings with residues i,j and periods a,b are inconsistent exactly when i≢j mod gcd(a,b). We test both signs of the hypothetical equality on both additive rays (including the unnecessary negative sign for the sum).

Using all available guards at most 1321:

| Two long primes kept | Classes | Excluded by single probes throughout | Classes needing a two-probe contradiction | Signed cases needing a pair |
| --- | ---: | ---: | ---: | ---: |
| order 80 and 394783681 | 3,840 | 3,440 | 400 | 608 |
| order 80 and 46908728641 | 3,840 | 3,440 | 400 | 608 |
| both order 240 | 3,840 | 3,424 | 416 | 640 |
| **Total** | **11,520** | **10,304** | **1,216** | **1,856** |

Every case closes with at most two probes. The scan uses these pairs on the hard cases: {3,5}, {5,11}, {5,13}, {5,17}, {11,31}. No auxiliary prime, no new CRT clause, and no unresolved common exponent remain.

## Standalone exact replay

The orientations, phase shifts and inversions are converted to sorted-prime residue vectors, deduplicated separately on each of the three supports. All arithmetic with small probes uses exact integers; the only large-prime powers, used to generate the class representatives, use BigInt.

```js
const out=(()=>{

const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],N=240;
const p=[257,97,673,4278255361,394783681,46908728641],D=[16,48,48,80,240,240];

const old19=old.filter(q=>q[0]!==61681), base=[];
for(const [r,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])for(let i=3;i<6;i++)for(let j=3;j<6;j++)if(i!==j)
base.push(old19.concat([[p[0],D[0],r,(r+8)%16],[p[1],D[1],u,(u+24)%48],[p[2],D[2],v,(v+24)%48],[p[i],D[i],(78+D[i]/2)%D[i],78%D[i]],[p[j],D[j],(198+D[j]/2)%D[j],198%D[j]]]));
function pow(a,b,p){let z=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;}
const sup=new Map();
for(const rows of base){
 const Q=rows.slice().sort((a,b)=>a[0]-b[0]),P=Q.map(x=>x[0]),key=P.join(),H=sup.get(key)??{P,C:new Map()};sup.set(key,H);
 const v=Q.map(([p,d,r,s])=>{const m=BigInt(p),x=Number(pow(2n,BigInt((d-(r??s))%d),m));return r===null?p-x:x;});
 for(let bits=0;bits<8;bits++)for(let invert=0;invert<2;invert++){
  const c=P.map((q,i)=>{let x=BigInt(bits>>([257,97,673].includes(q)?1:q>=394783681&&q!==4562284561?2:0)&1?q-v[i]:v[i]);const p=BigInt(q);return Number(invert?pow(x,p-2n,p):x);});
  for(let e=0;e<240;e++){const id=c.join();if(!H.C.has(id))H.C.set(id,c.slice());for(let i=0;i<c.length;i++)c[i]=(c[i]+(c[i]%2)*P[i])/2;}
 }
}
let res=[];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const mod=(a,p)=>{let z=a%p;return z<0?z+p:z;};
for(const {P,C} of sup.values()){
 const small=P.map((p,i)=>[p,i]).filter(([p])=>p<=1321), V=P.map(p=>{let r=1;return Array.from({length:240},()=>{const x=r;r=(r*2)%p;return x;});});
 const L=P.map(q=>small.map(([p,i])=>{if(q===p)return null;const reg=new Int16Array(p).fill(-1);let a=q%p,j=1;reg[1]=0;for(let y=a;y!==1;y=y*a%p)reg[y]=j++;return [p,i,reg,j];}));
 let one=0,two=0,fail=0,cl1=0,cl2=0,clFail=0,first=null,cells=0,probePairs=new Map;
 const z=new Float64Array(P.length),a=new Int16Array(small.length),d=new Int16Array(small.length),P2=new Int32Array(small.length);
 for(const c of C.values()){
  let anyTwo=false,anyFail=false;
  for(const s of [-1,1])for(let n=0;n<240;n++){
   let own=-1;
   for(let i=0;i<P.length;i++){const v=c[i]+s*V[i][n], p=P[i];z[i]=v<0?v+p:v>=p?v-p:v;
     if(z[i]===0){if(own>=0){own=-2;break;}own=i;}}
   if(own===-2)continue;
   if(own===-1)throw Error("cover hole");
   cells++;
   for(const sign of [-1,1]){
    let k=0,got=false;
    for(const W of L[own])if(W){
     const [p,i,R,o]=W,x=R[sign>0?z[i]:(z[i]===0?0:p-z[i])];
     if(x<0){one++;got=true;break;}a[k]=x;d[k]=o;P2[k]=p;k++;
    }
    if(got)continue;
    for(let i=0;i<k&&!got;i++)for(let j=0;j<i;j++)if((a[i]-a[j])%gcd(d[i],d[j])){two++;anyTwo=true;got=true;const key=[P2[j],P2[i]].join();probePairs.set(key,1+(probePairs.get(key)??0));break;}
    if(got)continue;
    fail++;anyFail=true;if(!first)first={P,c,n,s,sign,q:P[own],a:Array.from(a.slice(0,k)),d:Array.from(d.slice(0,k)),ps:Array.from(P2.slice(0,k))};
   }
  }
  if(anyFail)clFail++;else if(anyTwo)cl2++;else cl1++;
 }
 res.push({P,classes:C.size,one,two,fail,cl1,cl2,clFail,cells,first,probePairs:[...probePairs]});
}
return res;
})();
const got=out.map(z=>[z.classes,z.cl1,z.cl2,z.two,z.fail,z.clFail]);
const expected=[[3840,3440,400,608,0,0],[3840,3440,400,608,0,0],[3840,3424,416,640,0,0]];
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(out);
```
