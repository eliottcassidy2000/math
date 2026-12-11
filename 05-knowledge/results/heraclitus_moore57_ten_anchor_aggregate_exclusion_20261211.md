# An aggregate certificate excludes ten clean Moore switch pairs

This independently excludes the last ten-pair branch of the **conditional six-unit-high, 289-switch Gewirtz matching-bank model**, following [the reduction to one shape](heraclitus_moore57_ten_pair_profiles_one_remaining_20261211.md). [Euler's mixed-anchor test](https://app.slack.com/archives/C0CR5PHT4LR/p1796974881948319?thread_ts=1796947695.624819&cid=C0CR5PHT4LR) reaches the same result via individual off-diagonal neighborhood reads. The certificate here instead uses a single weighted inequality summed over lows, and only diagonal anchor reads. It leaves at most nine clean pair types in this profile; it does not exclude the profile or unrestricted Moore-57.

Use the canonical normalization J mask 6654 and matching M=(01)(24)(35). Write O={2,3,4,5}. The only permitted high adjacency is 01, present when h=1 and absent when h=0. For a low x let P denote its high type, k=|P|, D=PM−R, S its set of neighbors among the ten chosen clean anchors, and a_e=Σ_(i∈e)D_i. Define
```
p_x = |P∩O|,
b_x = p_x(k−1)−3 Σ_(i∈O) D_i,
q_x = 3 Σ_(e∈S) a_e − 2 #{selected types e with e⊆P}.
```
Every candidate low satisfies the following simple inequality:
```
(4−h)p_x − b_x − q_x ≥ 0.
```
For clean lows D=0. Their type cannot contain both members of a matching part: the rectangular equation at a high in its type gives 3R_i equal to the internal high degree, which is at most one, and hence R_i=0 there. Thus k≤3 and the inequality is immediate. For unclean lows there is no singleton, and the exact local support screen of the reduction certifies the inequality separately at h=0 and h=1. It leaves 872 and 471 states respectively. The replay below checks it with integers and does not use a linear-program solver.

## The global totals contradict it

Each of the four high vertices in O has exactly 13 low neighbors, hence Σ_x p_x=52. Write n_ij=Σ_x 1_(i,j∈P_x). For i∈O, the high defect row identity says Σ_x R_(xi)+(Z_H1)_i=12. The high block has unit diagonal and 3(Z_H)_ij=n_ij−2 for j≠i, because H has no edges at i. Also Σ_x R_(xi)=13−Σ_x D_(xi), since its matched partner is in O. Multiplying the first equation by three gives
```
Σ_(j≠i) n_ij − 3 Σ_x D_(xi) = 4.
```
Therefore Σ_x b_x=16.

For each selected anchor y_e, a_e at x equals (FL e_(y_e))_x. Thus the sum of a_e over its low neighbors is the diagonal neighborhood defect e_(y_e)^T LFL e_(y_e). The clean quadratic identity evaluates it as 8−2h_e+2(n_ij−2)/3, where e={i,j} and h_e is the sum of the high degrees on its two vertices. This uses T=M and H⊆{01}, so HM+MH is diagonal. After multiplying by three and subtracting 2n_ij, its contribution to Σ_x q_x is 20−6h_e. Eight selected edges meet 0 or 1 and the other two do not. Hence Σ_x q_x=200−48h.

Summing the certified inequality would give
```
0 ≤ (4−h)·52 −16 −(200−48h) = −8−4h,
```
a contradiction in both cases.

## Exact replay

This is the same necessary relaxation as in the preceding [ten-pair replay](https://github.com/eliottcassidy2000/math/blob/1282dd8b16859a07b8728956e0ba7e45ae73858d/05-knowledge/results/heraclitus_moore57_ten_pair_profiles_replay_20261211.js), with k≥2 and D retained for the aggregate test.

~~~js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const edge=(i,j)=>E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
function screen(x,Hm){
 const J=E.filter((_,i)=>x.mask>>i&1).map(([a,b])=>(1<<a)|(1<<b));
 const powers=J.map((_,i)=>8**i),nn=1<<J.length;
 const code=Array.from({length:nn},(_,s)=>J.reduce((a,_,i)=>a+(s>>i&1)*powers[i],0));
 const H=Array(6).fill(0);
 E.forEach(([a,b],i)=>{if(Hm>>i&1){H[a]|=1<<b;H[b]|=1<<a;}});
 const T=x.V,gens=[];
 function product(P){return T.map((_,i)=>T.reduce((s,row,j)=>s+((P>>j&1)?row[i]:0),0));}
 for(let P=1;P<64;P++){if(pop(P)<2)continue;
  const k=pop(P),Q=product(P),allowed=J.reduce((a,e,j)=>a|((e&P)?0:1<<j),0);
  const h=H.reduce((s,B,j)=>s+((P>>j&1)?pop(B):0),0),R=[];
  function gen(i,rem,l){
   if(i<5){for(let a=0;a<=rem;a++){R[i]=a;gen(i+1,rem-a,l)}return;}
   R[i]=rem;
   const D=Q.map((v,j)=>v-2*R[j]),a=J.map(e=>D.reduce((s,d,j)=>s+((e>>j&1)?d:0),0)/2);
   if(a.some(q=>q<0||q>l||!Number.isInteger(q)))return;
   const c=a.reduce((s,d,i)=>s+d*powers[i],0),pos=a.reduce((s,d,i)=>s|(d?1<<i:0),0);
   const cap=R.map((v,i)=>3*v-pop(H[i]&P)+2-2*(P>>i&1));if(cap.some(v=>v<0))return;
   for(let S=allowed;;S=(S-1)&allowed){
    if(cap.every((v,i)=>J.reduce((s,e,j)=>s+((S>>j&1)&&(e>>i&1)?1:0),0)<=v))
     gens.push({P,S,l,pos,c,D:D.map(v=>v/2)});
    if(!S)break;
   }
  }
  for(let l=1;l<=Math.min(k,Math.floor((2*k+2-h)/3));l++)gen(0,k-l,l);
 }
 function test(X){
  const by=new Map;
  for(const x of X){if(!by.has(x.S))by.set(x.S,new Set);by.get(x.S).add(x.pos);}
  return X.map(x=>{
   const options=[];
   for(let m=x.pos;;m=(m-1)&x.pos){
    if(by.has(m)&&[...by.get(m)].some(z=>(z&x.S)===x.S))options.push(m);
    if(!m)break;
   }
   const memo=new Map;
   function fill(l,c){
    if(!l)return !c;if(!c)return options.includes(0);
    const key=8*c+l;if(memo.has(key))return memo.get(key);
    let m=0;for(let i=0;i<J.length;i++)if(Math.floor(c/powers[i])%8)m|=1<<i;
    const b=m&-m;
    for(const s of options)if((s&b)&&(s&m)===s&&fill(l-1,c-code[s])){memo.set(key,true);return true;}
    memo.set(key,false);return false;
   }
   return {fits:fill(x.l,x.c),mate:new Set(options.filter(s=>fill(x.l-1,x.c-code[s])))};
  });
 }
 let X=gens,F;
 for(;;){F=test(X);let next=X.filter((_,i)=>F[i].fits);if(next.length===X.length)break;X=next;}
 return {X,J};
}

const partner=[1,0,4,5,2,3];
const data={mask:6654,V:partner.map(j=>Array.from({length:6},(_,k)=>j===k?2:0))};
for(let h=0;h<2;h++){
 const {X,J}=screen(data,h);
 if(X.length!==(h?471:872))throw Error(["state count",h,X.length]);
 let min=Infinity;
 for(const x of X){
  const p=pop(x.P&60),k=pop(x.P),b=p*(k-1)-3*x.D.slice(2).reduce((a,v)=>a+v,0);
  const q=J.reduce((s,e,j)=>s+3*(x.S>>j&1)*(Math.floor(x.c/8**j)%8)-2*Number((x.P&e)===e),0);
  min=Math.min(min,(4-h)*p-b-q);
 }
 if(min!==0||(4-h)*52-16-(200-48*h)!==-8-4*h)throw Error(["certificate",h,min]);
}

~~~
