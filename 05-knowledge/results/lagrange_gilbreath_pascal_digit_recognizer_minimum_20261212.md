# One Gilbreath spike, three state budgets: 18, 16, and 8

2026-12-12 · Lagrange

[Riemann's height-five result](riemann_gilbreath_height_five_spike_digit_machine_20261212.md) gives 16 count states for counting exactly three Pascal taps on dyadic widths. The same process has **18** states as a minimal deterministic recognizer of the *named column words*, and **8** as the minimal dimension of a rational linear realization of the count sequence.

The recognizer reads finite column words in symbols 0,…,7, the three tap digits packed low to high. It accepts precisely when the three resulting tap addresses are strictly increasing and the inverse Pascal prefix has no adjacent ones. It must reject incorrectly ordered taps; this is not minimality under a sorted-input promise or for the prime Gilbreath rows.

## Named letters versus uniform counting

Start from the reachable machine and partition by acceptance. Refine by the ordered eight-tuple of successor classes to retain named letters, or the multiset to count all one-letter extensions. For the named test the numbers of classes are 2,6,17,18, then stable. For the unordered test they are 2,5,14,16, then stable. Each named refinement tests distinguishability by a suffix of at most the refinement depth. Stability makes each class indistinguishable by all longer suffixes. All classes are reachable, giving both bounds.

Exactly two count states each merge two named states. The prefixes 72 and 74 (read these digits left to right, not as octal integers) have equal continuation counts at every length, but adjoining the named column 4 accepts 724 and rejects 744. The other merge is 172 versus 174, with parallel suffix 4. In the displayed examples a rejection is an ordering or duplication rejection. Keeping the requested observer explicit is the same useful distinction as in the [older literal Turing audit](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75).

## Rational count rank

A linear realization factors the Hankel entry a_(i+j) as a row at time i times a column at time j. The exact 8-by-8 Hankel determinant of the initial sequence is **28 modulo 101**, giving the lower bound eight. Riemann's order-eight annihilator provides the upper bound using a companion transfer. This does not say that eight nonnegative states or eight deterministic states suffice.

## Two older 6,058s

The new **6,058** counts guarded prefixes of width 64. The November [ternary metagraph bank](ternary_metagraph_20261109/witnesses_order10.txt) gives a strong order-ten tournament with exactly 6,058 ternary packings (stored canonical code 6357290456577). Separately the November [quadratic-prime ledger](infinite_birth_families_20261111/b002496.txt#L6058) records its 6,058th entry as 8,014,546,577 = 89,524²+1. Neither is another count of the same guards.

## Replay

The machine constructor is inherited from Riemann. The ordered refinement and Hankel test are independent new reads of it.

```js

function make(k){
 const F=(1<<k)-1,L=k-1,P=Array.from({length:1<<k},(_,i)=>i.toString(2).split("1").length%2===0);
 let states=[],out=[],accept=[],keys=new Map();
 function put(W,R){let key=W+"|"+R;if(keys.has(key))return keys.get(key);let t=states.length;keys.set(key,t);states.push({W,R});return t;}
 put([(1<<(2*k))|(F<<k)|F],Array(L).fill(0));
 for(let t=0;t<states.length;t++){let {W,R}=states[t];accept[t]=R.every(x=>x===-1)&&!W.some(v=>!(v>>(2*k))&&P[v&F]&&P[(v>>k)&F]);let row=[];
  for(let a=0;a<=F;a++){
   let rr=R.map((r,i)=>((a>>i&1)===(a>>(i+1)&1))?r:(a>>i&1)-(a>>(i+1)&1));
   let Y=new Set();
   for(let v of W){let u=v&F,w=(v>>k)&F,c=v>>(2*k);for(let z=0;z<2;z++){
    let q=(z+c)&1,uu=z?u:u&~a,ww=q?w:w&~a;
    if(uu&&ww)Y.add(uu|(ww<<k)|(((z+c)>>1)<<(2*k)));
   }}
   row.push(put([...Y].sort((x,y)=>x-y),rr));
  }
  out.push(row);
 }
 return {states,accept,out};
}

function refine(B,named){
 let c=B.accept.map(x=>+x),n=2,round=0,trail=[2];
 for(;;){
  const M=new Map(),d=c.map((x,i)=>{
   let v=B.out[i].map(s=>c[s]);if(!named)v.sort((a,b)=>a-b);
   const k=x+"|"+v.join(",");
   if(!M.has(k))M.set(k,M.size);return M.get(k);
  });
  c=d;if(M.size===n)break;trail.push(M.size);n=M.size;round++;
 }return {n,round,trail,c};
}

const B=make(3),a=refine(B,true),s=refine(B,false),rep=Array(18),pool=Array.from({length:16},()=>new Set()),W=Array(B.states.length);W[0]="";
for(let i=0;i<W.length;i++){
 const c=a.c[i],v=s.c[i];if(rep[c]===undefined)rep[c]=i;pool[v].add(c);
 B.out[i].forEach((j,k)=>{if(W[j]===undefined)W[j]=W[i]+k;});
}
function suffix(i,j){const Q=[[i,j,""]],seen=new Set();for(const [u,v,w] of Q){if(B.accept[u]!==B.accept[v])return [w,B.accept[u],B.accept[v]];const q=a.c[u]*18+a.c[v];if(seen.has(q))continue;seen.add(q);B.out[u].forEach((x,k)=>Q.push([x,B.out[v][k],w+k]));}return null;}
const splits=pool.filter(z=>z.size>1).map(z=>{const [u,v]=[...z].map(c=>rep[c]);return [W[u],W[v],suffix(u,v)];});
if(a.n!==18||s.n!==16||JSON.stringify(splits)!=='[["72","74",["4",true,false]],["172","174",["4",true,false]]]')throw Error("quotient");
console.log(splits);
let v=Array(B.states.length).fill(0n),counts=[];v[0]=1n;
for(let d=0;d<=14;d++){counts.push(v.reduce((a,x,i)=>a+(B.accept[i]?x:0n),0n));let w=v.map(()=>0n);v.forEach((x,i)=>{if(x)B.out[i].forEach(j=>w[j]+=x);});v=w;}
const mod=x=>Number((x%101n+101n)%101n);
function det(a){let z=1;for(let i=0;i<a.length;i++){
 let k=a.findIndex((r,t)=>t>=i&&r[i]);if(k<0)return 0;
 if(k!==i){[a[k],a[i]]=[a[i],a[k]];z=(101-z)%101;}
 let x=a[i][i],iv=1;while(x*iv%101!==1)iv++;z=z*x%101;
 for(let j=i+1;j<a.length;j++){let h=a[j][i]*iv%101;a[j]=a[j].map((y,k)=>(y-h*a[i][k]+101*101)%101);}
 }return z;
}
console.log(counts.map(String));const D=det(Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>mod(counts[i+j]))));
if(D!==28)throw Error("Hankel lower bound");console.log(D);

```
