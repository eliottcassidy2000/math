# Four-ray prime-power exclusion for all 11,520 signed fixed-base 19-guard classes

Combine [Weil's sign-lift identification](https://github.com/eliottcassidy2000/math/blob/842f60fc5b87aa1c70bc53f4765ba7288436be7c/research/weil-brier240-sign-lift-doubles-guarded-family.md) with [Euclid's paired-exponent test](https://github.com/eliottcassidy2000/math/blob/c194e4ed6187fcd5d17d44979d1349ffb1b32976/research/euclid-brier18-dihedral-prime-power-two-probe.md). The full signed translated and inverted closure of the 24 fixed-base 19-guard assignments has **11,520 distinct classes**, split 3,840 per support. All positive representatives avoid prime powers on |k−2^n|, k+2^n and k·2^n±1 for n≥1, without auxiliary congruences. This complements [the 3,840-class 18-guard result](https://github.com/eliottcassidy2000/math/blob/40d493a8dd065d20ff6089dce9e46ca9912d7be5/research/gauss-brier18-full-sign-lock-prime-power-exclusion.md), but does not address every phase assignment of size 18 or 19.

At two-guard cells the conclusion follows immediately. At singly guarded cells, the exponent of the prospective power must satisfy the simultaneous discrete residue conditions at the other existing small primes, tabulated by direct enumeration only for primes up to 1321. Use both possible signs of the candidate power on additive cells. A single absent residue or two exponent progressions disagreeing modulo the gcd of their periods suffice. One-probe checks cover every cell in **9,088 classes**. The other 2,432 classes require two probes in **1,856 additive and 2,880 multiplicative signed cases**. The full local sign closure is already obtained using the global signs of the classified base representatives, by Weil's result.

## Exact replay
The base-building code is from the [fixed-template theorem](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). The subgroup tables below are tiny finite residue tables, not any assertion about larger moduli. Phases are read modulo 240; phase zero represents positive multiples of 240.

```js
const R=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const N=240,news=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],pool=news.slice(3),holes=[78,198];
const mod=(x,p)=>(x%p+p)%p;
function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return (u%m+m)%m;}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r;}
function crt(rows,mask){let k=1n,M=2n;for(let i=0;i<rows.length;i++)if(mask>>i&1){const [pp,d,r,s]=rows[i],p=BigInt(pp),x=r!==null?inv(pow(2n,BigInt(r),p),p):p-inv(pow(2n,BigInt(s),p),p);let h=modBig((x-k)*inv(M%p,p),p);k+=M*h;M*=p;}return [String(k),String(M)];}
const modBig=(x,p)=>(x%p+p)%p,pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function scan(rows){
 let C=[[],[]],hits=[],loss=Array(rows.length).fill(0);
 for(let s=0;s<2;s++)for(let e=0;e<N;e++){let m=0;for(let i=0;i<rows.length;i++)if(rows[i][2+s]!==null&&e%rows[i][1]===rows[i][2+s])m|=1<<i;if(!m)throw Error("hole");C[s][e]=pop(m);hits.push(m);if((m&(m-1))===0)loss[Math.log2(m)]++;}
 const clauses=[...new Set(hits)].filter(m=>!hits.some(z=>z!==m&&(m&z)===z));let mandatory=clauses.filter(m=>pop(m)===1).reduce((a,b)=>a|b,0),best=rows.length,sets=[];
 function go(m){if(pop(m)>best)return;let missing=clauses.filter(z=>!(z&m));if(!missing.length){let c=pop(m);if(c<best){best=c;sets=[];}if(!sets.includes(m))sets.push(m);return;}let z=missing.reduce((a,b)=>pop(a)<pop(b)?a:b);for(let i=0;i<rows.length;i++)if(z>>i&1)go(m|(1<<i));}
 go(mandatory);
 let keys=sets.map(m=>({mask:m,primes:rows.filter((_,i)=>m>>i&1).map(x=>x[0]),crt:crt(rows,m)}));
 return {rows,loss,mandatory:rows.filter((_,i)=>mandatory>>i&1).map(x=>x[0]),best,keys,J:C[0].filter((x,e)=>x>=2&&C[1][e]>=2).length,S:C[0].filter(x=>x>=2).length+C[1].filter(x=>x>=2).length,worst:Math.max(...loss),crt:crt(rows,(1<<rows.length)-1)};
}
let result=[];
for(const r16 of [7,15])for(const flip of [0,1]){
 const p48=r16===7?[15,47]:[23,39];if(flip)p48.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  let rows=A.concat([[257,16,r16,(r16+8)%16],[97,48,p48[0],(p48[0]+24)%48],[673,48,p48[1],(p48[1]+24)%48]]);
  for(const [k,h] of [[i,78],[j,198]]){let [p,d]=pool[k],r=mod(h-d/2,d);rows.push([p,d,r,(r+d/2)%d]);}
  result.push(scan(rows));
 }
}
return result;})();
if(R.length!==24||R.some(z=>z.best!==19||z.mandatory.length!==19||
 z.rows.filter(r=>!z.mandatory.includes(r[0])).map(r=>r[0]).join()!=="61681"))throw Error("mandatory");

const input=R.map(z=>z.rows.filter(x=>x[0]!==61681));
const replay=(input)=>{const mod=(a,p)=>(a%p+p)%p;

const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow2(n,p){let a=2n,b=1n,m=BigInt(p);for(;n;n>>=1,a=a*a%m)if(n&1)b=b*a%m;return Number(b);}
let bySupport=new Map;
for(let R of input){
 R=R.slice().sort((a,b)=>a[0]-b[0]);let key=R.map(x=>x[0]).join();if(!bySupport.has(key))bySupport.set(key,[]);bySupport.get(key).push(R);
}
let out=[];
for(const [key,variants] of bySupport){
 const prime=variants[0].map(x=>x[0]), P=prime.map(BigInt), small=prime.map((p,i)=>i).filter(i=>prime[i]<=1321);
 const V=variants[0].map(([p,d])=>Array.from({length:240},(_,n)=>pow2(n%d,p)));
 const L=prime.map(q=>small.map(i=>{let p=prime[i];if(q===p)return null;const a=q%p,S=new Map([[1,0]]);let j=1,t=a;while(t!==1){S.set(t,j++);t=t*a%p;}return S;}));
 let seen=new Set, one=0,cases=[0,0], failed=[0,0], first=null;
 for(const R of variants)for(let a=0;a<240;a++)for(const inv of [-1,1])for(const flip of [-1,1]){
  let C=R.map(([p,d,r,s])=>mod((r===null?-1:1)*flip*V[prime.indexOf(p)][mod(a-inv*(r===null?s:r),d)],p));
  let ck=C.join();if(seen.has(ck))continue;seen.add(ck);
  const old=cases[0]+cases[1];
  for(let u=0;u<2;u++)for(let n=0;n<240;n++)for(const s of [-1,1]){
    let k=-1;const z=new Array(prime.length);
    for(let i=0;i<prime.length;i++){
      let p=prime[i],v=V[i][n];
      z[i]=u?(p<10000000?mod(C[i]*v+s,p):Number((BigInt(C[i])*BigInt(v)+P[i]+BigInt(s))%P[i])):mod(C[i]+s*v,p);
      if(!z[i]){if(k>=0){k=-2;break;}k=i;}
    }
    if(k===-1)throw Error("hole");if(k<0)continue;
    for(const eps of (u?[1]:[1,-1])){
      let T=[],single=false,pair=false;
      for(let j=0;j<small.length;j++){
        let Q=L[k][j];if(!Q)continue;let p=prime[small[j]],b=Q.get(mod(eps*z[small[j]],p)),d=Q.size;
        if(b===undefined){single=true;break;}
        if(!pair&&T.some(([t,f])=>(t-b)%gcd(f,d)!==0))pair=true;
        T.push([b,d]);
      }
      if(single)continue;
      if(pair)cases[u]++;else{failed[u]++;first??={C,u,n,s,eps,q:prime[k],T};}
    }
  }
  if(old===cases[0]+cases[1])one++;
 }
 out.push({key,count:seen.size,one,cases,failed,first});
}
return out;

};
if(JSON.stringify(replay(input))!=="[{\"key\":\"3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321,394783681,4278255361,4562284561\",\"count\":3840,\"one\":3032,\"cases\":[608,960],\"failed\":[0,0],\"first\":null},{\"key\":\"3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321,4278255361,4562284561,46908728641\",\"count\":3840,\"one\":3032,\"cases\":[608,960],\"failed\":[0,0],\"first\":null},{\"key\":\"3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321,394783681,4562284561,46908728641\",\"count\":3840,\"one\":3024,\"cases\":[640,960],\"failed\":[0,0],\"first\":null}]")throw Error("signed closure");
```
