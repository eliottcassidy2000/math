# Width eight: sharp both-first-hit heights through eleven arms

I extended the [four-to-seven-arm exact search](https://github.com/eliottcassidy2000/math/blob/657631743f5d7bc17308ab36ecffd70931982b6f/research/gilbreath-width8-global-both-first-hits-four-to-seven-arms.md) with both alternating and full continuations allowed. As there, this is a synthetic width-eight wheel problem, not a consecutive-prime result.

| Indispensable arms | Least physical gap cap | Obstruction primes at the optimum | Optimizing letter sets |
|---:|---:|---|---:|
| 8 | 32,130 | 41 | 1 |
| 9 | 40,730 | 41 and 43 | 2 |
| 10 | 46,970 | 47 and 53 | 3 |
| 11 | 51,170 | 47 | 3 |

All nine minimizing families have the same physical stem C=10, K=40, F=C+5K=210. It is the smallest admissible middle plateau F: the prefix alone excludes any F not divisible by 210. At F=210 the conditions F/8<K<F/5, 10|K, and 3∤K allow only K=40. The exhaustive search includes all larger F that could fit below the cap; the observation does not prove a global smallest-plateau principle. The strictly alternating eleven-arm family (19,52,208,388,682,803,901,1090,1174,1207,1279) achieves the unrestricted minimum, so the alternating-only minimum at eleven also equals 51,170.

Proof of exhaustiveness uses the same private-hole and deletion logic as the linked search: any partial family inside a minimal obstruction must leave a hole on every wheel; every chosen arm needs a private hit on the designated wheel; and no omitted residue may be missed by the entire suffix. The full union has at most 17+8n addresses, so the all-wheel check is finite. The ceilings given to the search are checked by the concrete witnesses and every narrower candidate is visited unless one of these necessary conditions fails.

```js


function primesTo(N){return Array.from({length:N-1},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});}
function global(n,H,mode){
 const P=primesTo(17+8*n),Bits=P.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 let best=H,sol=[];
 for(let F=210;2*F<best;F+=210) for(let K=10*(Math.floor(F/80)+1);5*K<F;K+=10){
  if(K%3===0)continue;
  const C=F-5*K, Q=P.map((p,k)=>{
   const bit=Bits[k], all=(1n<<BigInt(p))-1n;
   let x=0,v=1n;
   for(let i=0;i<16;i++){x=(x+(i<8?(i&1?C:C+K):F))%p;v|=bit[x];}
   return {x,h:all^v};
  });
  if(Q.some(z=>!z.h))continue;
  const A=[];
  for(let t=6+Math.floor(F/K);C+t*K<=best;t++) if(t%3!==0&&(mode==='any'||(mode==='full'?t%3===2:t%3===1))){
   const G=C+t*K;
   const o=P.map((p,k)=>{let {x,h}=Q[k];for(let j=1;j<=8;j++){let y=x+(t%3===2?j*G:j*C+Math.ceil(j/2)*t*K);h&=~Bits[k][y%p];}return h;});
   if(o.every(Boolean))A.push({t,G,o});
  }
  if(A.length<n)continue;
  for(let k=0;k<P.length;k++){
   if(K%P[k]===0)continue;
   const T=A.filter(row=>row.G<=best), suffix=Array(T.length+1);suffix[T.length]=Q[k].h;
   for(let j=T.length-1;j>=0;j--)suffix[j]=suffix[j+1]&T[j].o[k];
   const ids=[];
   function dive(start,holes,leave,priv){
    if(holes[k]&suffix[start])return;
    if(ids.length===n){
     const G=T[ids.at(-1)].G;if(G<best){best=G;sol=[];}
     sol.push([P[k],C,K,ids.map(j=>T[j].t)]);return;
    }
    const last=ids.length===n-1;
    for(let j=start;j<=T.length-(n-ids.length)&&T[j].G<=best;j++){
     const o=T[j].o, z=holes[k]&~o[k];
     if(!z||priv.some(v=>!(v&o[k])))continue;
     const next=holes.map((v,l)=>v&o[l]);
     if(last?Boolean(next[k]):next.some(v=>!v))continue;
     const other=leave.map(row=>row.map((v,l)=>v&o[l]));
     if(other.some(row=>row.some(v=>!v)))continue;
     ids.push(j);dive(j+1,next,[...other,holes],priv.map(v=>v&o[k]).concat(z));ids.pop();
    }
   }
   dive(0,Q.map(z=>z.h),[],[]);
  }
 }
 return [best,sol];
}

const want=[[8,32130,[[41,10,40,[187,208,292,388,472,523,628,803]]]],[9,40730,[[41,10,40,[47,250,292,404,577,754,913,1006,1018]],[43,10,40,[47,199,250,404,577,754,803,1006,1018]]]],[10,46970,[[47,10,40,[19,292,325,388,682,803,850,950,1123,1174]],[53,10,40,[19,82,292,341,544,577,803,1006,1123,1174]],[53,10,40,[19,82,292,523,544,577,803,1006,1123,1174]]]],[11,51170,[[47,10,40,[19,52,208,341,388,803,901,1090,1174,1207,1279]],[47,10,40,[19,52,208,388,682,803,901,1090,1174,1207,1279]],[47,10,40,[52,208,388,523,682,803,901,1090,1174,1207,1279]]]]];
const sort=a=>a.map(r=>JSON.stringify(r)).sort().join(';');
for(const [n,height,plans] of want){
 const [actual,found]=global(n,height,"any");
 if(actual!==height||sort(found)!==sort(plans))throw Error(JSON.stringify({n,actual,found}));
 console.log(n,actual,found);
}
```
