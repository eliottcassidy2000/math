# The sharp two-erasure separation takes exactly 62 fixed times

**Three-erasure closure.** Euler later excluded 63 and verified the 64-bank in the [pinned integer certificate](https://github.com/eliottcassidy2000/math/blob/1889dadeb51857602a47c07104529055b339f277/research/lonely-runner-fifth-grid-three-erasure-certificate/README.md). I reran its checker with all six pinned data chunks: 1,864 leaves and 188,036 distinct supports, exit 0 (`exact optimum 64`). Thus the exact 2-, 3-, 4-erasure sequence is **62, 64, 72** at margins 36/512, 35/512, 33/512. The earlier partial three-erasure proof below is kept with its own scope.

For the normalized nine-mover family failing the four earlier grids at threshold 1/16, the [full fifth-grid erasure curve](https://github.com/eliottcassidy2000/math/blob/32ebc74272acf3a228439b706f9e4c73df49fcf1/research/lonely-runner-fifth-grid-erasure-margin-curve-and-matching-bank.md) gives sharp numerator margins 36, 35, 33 under two, three, four erasures, respectively. The denominator is 512 throughout. The exact two- and four-erasure bank optima are **62** and **72**, respectively. For three erasures the fixed bank is bracketed at **63–64**. These statements are for the normalized family, not the unnormalized clock or the general conjecture.

## A counting certificate with overlap credits

Each physical lift has a support of successful times. A valid bank must meet each support in at least e+1 points. Every point in an exactly (e+1)-element support is compulsory. Remove those forced points F and subtract their contribution from the remaining support demands. Thus each residual condition is |U intersect B_j|>=d_j, where U is the remaining bank.

Select a short list of these true residual constraints. Let w_i count how often point i occurs in the list, and set K=sum_j d_j − sum_i max(0,w_i−1). Then for **any** feasible residual bank U,
`
|U|−K = sum_j (|U intersect B_j|−d_j)
        + sum_{i outside U, w_i>=2}(w_i−1)
        + sum_{i in U, w_i=0} 1 .
`
Thus all three terms are independent, nonnegative expenditures. The selected lists below have 24,25,17 constraints and yield total lower bounds 60,59,70 respectively, including the forced names. This is stronger than the lower bound from the pair graph alone: in the 36 case that graph yields only 46 even when all zero-slack pairs are extracted from every residual constraint of slack one.

At equality, all weighted-overlap points are chosen and no point outside the selected supports is chosen. Every selected constraint is tight. At one above K there are only three possible changes to those equalities: one support may get one extra hit, one point of weight two may be omitted, or one point of weight zero may be added. Use those cases plus the equality case. For numerator 36, all 51 modes are impossible: the check visits a total of 75 branching nodes, because forced cardinalities settle almost every mode. Then the literal 62-time bank in the replay meets every three-hit requirement. At 33, one unit of slack also fails, in 45,423 nodes across 47 modes, so 72 is sharp. At 35, two units of slack fail (7,777 nodes in 1,979 modes), and three units still fail (168,143 nodes in 41,349 modes), proving a lower bound of 63. The general mode generator distributes the at most three units among the same three nonnegative terms: outside points and overlaps choose 0 or their actual weight, and support excesses are nonnegative integers. The displayed upper banks are verified on every actual lift, not just on the short constraints used in the lower certificate.

## Replay

The normalized seed and physical support enumeration follow the cited erasure-curve proof. A constraint used for the lower certificate must be a literal residual support with its original demand; the replay verifies that provenance. Branching on an unassigned point tries both possibilities. Propagation only forces membership when all remaining points are necessary, or forbids further hits when an equality is already saturated. An aborted search is never counted as an exclusion. Bit i is the odd numerator 2i+1. The three numeric banks and the residual constraints are stored in decimal as exact BigInts.

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function margin(n){
 const S=seed(), A=Array.from({length:128},(_,i)=>2*i+1), bit=i=>1n<<BigInt(i);
 const M=Array.from({length:512},(_,v)=>A.reduce((a,t,i)=>canonical(v*t,512)>=n?a|bit(i):a,0n));
 const pool=new Set;
 for(const V of S){function f(i,x){if(i===15){pool.add(x);return;}f(i+1,x&M[V[i]]);f(i+1,x&M[V[i]+256]);}f(0,(1n<<128n)-1n);}
 const freq=Array(129).fill(0),pop=v=>{let c=0;for(;v;v&=v-1n)c++;return c;};
 for(const s of pool)freq[pop(s)]++;
 const words=s=>[0,32,64,96].map(k=>Number(s>>BigInt(k)&0xffffffffn)).join(",");
 return {pool:[...pool],min:freq.findIndex(x=>x),freq};
}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const pts=x=>Array.from({length:128},(_,i)=>i).filter(i=>x>>BigInt(i)&1n).map(i=>2*i+1);
function compress(value){
 const {f,rs}=value,F=BigInt(f);
 const R=rs.map(s=>{const [v,d]=s.split(":");return [BigInt(v),+d];}).sort((a,b)=>pop(a[0])-pop(b[0])||b[1]-a[1]);
 const A=[];for(const [v,d] of R)if(!A.some(([w,c])=>c>=d&&(v&w)===w))A.push([v,d]);return {F,A};
}

function equality(a,c,d){
 const pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const F=BigInt(a.F),P=a.P.map(BigInt),A=a.A.map(([v,k])=>[BigInt(v),k]),B=c.B.map(([v,k])=>[BigInt(v),k]);
 let seen=0n,H=0n;for(const [v] of B){H|=seen&v;seen|=v;}
 const O=((1n<<128n)-1n)&~(seen|F),base=pc(F)+B.reduce((s,[v,k])=>s+k,0)-B.reduce((s,[v])=>s+pc(v& H),0)+pc(H);
 let nodes=0,ans=0n,abort=false;
 function go(U,X){
  if(ans||abort)return;if(++nodes>200000){abort=true;return;}
  if(U&X)return;let x0=-1n,u0=-1n,M=[];
  while(U!==u0||X!==x0){
   u0=U;x0=X;M=[];
   for(const [b,d] of B){let h=pc(b&U),r=b&~(U|X),s=pc(r);if(h>d||h+s<d)return;if(h===d)X|=r;else if(h+s===d)U|=r;}
   for(const [v,k] of A){let d=k-pc(v&U);if(d<=0)continue;const r=v&~(U|X),s=pc(r);if(s<d)return;if(s===d)U|=r;else if(s-d<=3)M.push([r,d,s]);}
   if(U&X)return;
  }
  if(!M.length){for(const [v,k] of B)if(pc(v&U)<k){const r=v&~(U|X);M.push([r,k-pc(v&U),pc(r)]);break;}}
  if(!M.length){
    let z=P.find(v=>pc(v&(U|F))<d);
    if(!z){ans=U|F;return;}
    const r=z&~(U|F|X),k=d-pc(z&(U|F));if(pc(r)<k)return;A.unshift([z&~F,d-pc(z&F)]);M.push([r,k,pc(r)]);
  }
  const score=new Map();for(const[r,d,s] of M)for(let t=r;t;t&=t-1n){const b=t&-t;score.set(b,(score.get(b)||0)+(2**(3-(s-d))));}
  let best=0n,m=0;for(const [b,s] of score)if(s>m){m=s;best=b;}if(!best)throw Error("empty branch");
  go(U|best,X);go(U,X|best);
 }
 go(H,O);
 return {base,nodes,answer:ans.toString(),abort};
}
function one(a,c,d){
 const pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const F=BigInt(a.F),P=a.P.map(BigInt),A=a.A.map(([v,k])=>[BigInt(v),k]),B=c.B.map(([v,k])=>[BigInt(v),k]);
 let seen=0n,H=0n;for(const [v] of B){H|=seen&v;seen|=v;}
 let O=((1n<<128n)-1n)&~(seen|F); const base=pc(F)+B.reduce((s,[v,k])=>s+k,0)-B.reduce((s,[v])=>s+pc(v& H),0)+pc(H);
 let nodes=0,ans=0n,abort=false; const counters=[];
 function go(U,X){
  if(ans||abort)return;if(++nodes>200000){abort=true;return;}
  if(U&X)return;let x0=-1n,u0=-1n,M=[];
  while(U!==u0||X!==x0){
   u0=U;x0=X;M=[];
   for(const [b,d] of B){let h=pc(b&U),r=b&~(U|X),s=pc(r);if(h>d||h+s<d)return;if(h===d)X|=r;else if(h+s===d)U|=r;}
   for(const [v,k] of A){let d=k-pc(v&U);if(d<=0)continue;const r=v&~(U|X),s=pc(r);if(s<d)return;if(s===d)U|=r;else if(s-d<=3)M.push([r,d,s]);}
   if(U&X)return;
  }
  if(!M.length){for(const [v,k] of B)if(pc(v&U)<k){const r=v&~(U|X);M.push([r,k-pc(v&U),pc(r)]);break;}}
  if(!M.length){
    let z=P.find(v=>pc(v&(U|F))<d);
    if(!z){ans=U|F;return;}
    const r=z&~(U|F|X),k=d-pc(z&(U|F));if(pc(r)<k)return;A.unshift([z&~F,d-pc(z&F)]);M.push([r,k,pc(r)]);
  }
  const score=new Map();for(const[r,d,s] of M)for(let t=r;t;t&=t-1n){const b=t&-t;score.set(b,(score.get(b)||0)+(2**(3-(s-d))));}
  let best=0n,m=0;for(const [b,s] of score)if(s>m){m=s;best=b;}if(!best)throw Error("empty branch");
  go(U|best,X);go(U,X|best);
 }
 const modes=[[H,O,-1]];
 for(let z=O;z;z&=z-1n){const v=z&-z;modes.push([H|v,O^v,-1]);}
 for(let z=H;z;z&=z-1n){const v=z&-z;if(B.filter(([s])=>s&v).length===2)modes.push([H^v,O|v,-1]);}
 for(let j=0;j<B.length;j++)modes.push([H,O,j]);
 for(const [U,X,j] of modes){if(j>=0)B[j][1]++;const old=nodes;go(U,X);counters.push(nodes-old);if(j>=0)B[j][1]--;if(ans||abort)break;}
 return {base,nodes,modes:modes.length,processed:counters.length,answer:ans.toString(),abort};
}
function extraModes(a,c,d,gap){
 const pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const F=BigInt(a.F),P=a.P.map(BigInt),A=a.A.map(([v,k])=>[BigInt(v),k]),B=c.B.map(([v,k])=>[BigInt(v),k]);
 let seen=0n,H=0n;for(const [v] of B){H|=seen&v;seen|=v;}
 let O=((1n<<128n)-1n)&~(seen|F); const base=pc(F)+B.reduce((s,[v,k])=>s+k,0)-B.reduce((s,[v])=>s+pc(v& H),0)+pc(H);
 let nodes=0,ans=0n,abort=false;
 function go(U,X){
  if(ans||abort)return;if(++nodes>200000){abort=true;return;}
  if(U&X)return;let x0=-1n,u0=-1n,M=[];
  while(U!==u0||X!==x0){
   u0=U;x0=X;M=[];
   for(const [b,d] of B){let h=pc(b&U),r=b&~(U|X),s=pc(r);if(h>d||h+s<d)return;if(h===d)X|=r;else if(h+s===d)U|=r;}
   for(const [v,k] of A){let d=k-pc(v&U);if(d<=0)continue;const r=v&~(U|X),s=pc(r);if(s<d)return;if(s===d)U|=r;else if(s-d<=3)M.push([r,d,s]);}
   if(U&X)return;
  }
  if(!M.length){for(const [v,k] of B)if(pc(v&U)<k){const r=v&~(U|X);M.push([r,k-pc(v&U),pc(r)]);break;}}
  if(!M.length){
    let z=P.find(v=>pc(v&(U|F))<d);
    if(!z){ans=U|F;return;}
    const r=z&~(U|F|X),k=d-pc(z&(U|F));if(pc(r)<k)return;A.unshift([z&~F,d-pc(z&F)]);M.push([r,k,pc(r)]);
  }
  const score=new Map();for(const[r,d,s] of M)for(let t=r;t;t&=t-1n){const b=t&-t;score.set(b,(score.get(b)||0)+(2**(3-(s-d))));}
  let best=0n,m=0;for(const [b,s] of score)if(s>m){m=s;best=b;}if(!best)throw Error("empty branch");
  go(U|best,X);go(U,X|best);
 }
 const moves=[];
 for(let z=O;z;z&=z-1n){const v=z&-z;moves.push([1,0,v]);}
 for(let z=H;z;z&=z-1n){const v=z&-z;moves.push([B.filter(([s])=>s&v).length-1,1,v]);}
 for(let j=0;j<B.length;j++)moves.push([1,2,j]);
 function enroll(i,U,X,T,left){
  if(ans||abort)return;
  if(i===moves.length||!left){for(const [j,k] of T)B[j][1]+=k;go(U,X);for(const [j,k] of T)B[j][1]-=k;return;}
  const [w,k,v]=moves[i];enroll(i+1,U,X,T,left);
  if(w<=left){if(k===0)enroll(i+1,U|v,X^v,T,left-w);else if(k===1)enroll(i+1,U^v,X|v,T,left-w);else for(let j=1;j<=left;j++)enroll(i+1,U,X,[...T,[v,j]],left-j);}
 }
 enroll(0,H,O,[],gap);
 return {base,nodes,answer:ans.toString(),abort};}
const data=[[36,3,"25993809085135018585768241566398042313",[["332307632773946933980446920747778048",2],["42535458124394137146285226577985798144",2],["170141183460469250622306156701219291136",2],["151115728577728553681024",2],["1329227995939658377814479594642735104",1],["21433801432031768459797260888170299392",2],["17592186046464",1],["11723237702670822664577009349296128",2],["295147905179361214464",1],["10633823966279326983230457581754384384",1],["9444732965773654507520",2],["83076749746228648613404974665170944",1],["309485010109575444876493056",1],["20282409603652246884699554709504",1],["79228162661847297382475104257",2],["37778931862957162233856",1],["5316922124344470039816923084392235008",1],["77673483910310293487485440",2],["591520789457350426624",2],["39614081275578912870481527816",2],["5071240713745674130191058731012",2],["324518553658426731286755647946752",1],["20769187434141671697363420139495424",2],["36028797035741216",1]]],[35,4,"30604594163035177903110758398223466696",[["75557935783508361347072",1],["2417851639229258349429768",2],["154742504910672534362390544",1],["321122073756640481509376",2],["5317074243045134131178235786071900160",4],["10633823966279326983230457581754384384",1],["332307632771529082340654712444944384",1],["649037107316853453566312041156608",1],["20282409603652246884699554709504",1],["21444186025748838105831020208423174144",2],["1329227995785066988632384788834025472",2],["4835703280710316512509952",1],["41538374868278621028243970634022912",1],["1298074214633854490655362966880256",2],["295147905179361214464",1],["40569770967460518397791118032896",1],["4611721202799476864",1],["9444732965773654360064",1],["590295819154833801216",4],["77371252455336267449631232",1],["491848452231366409845163790696448",4],["19342813113851933860298784",4],["79228162514264337595691433985",1],["39614081266355540837921718272",1],["20769187434141671697363420139495424",2]]],[33,5,"41300420821637934301389260758682332408",[["79228162515417259098150797825",2],["2417851639229258349429768",3],["151115728577728553681024",2],["491848452231366409845163791749120",5],["21267647972172735242057840233476521984",2],["41700634145108424687454703477850112",5],["170473490459415460847487208072778088448",2],["633825309558847666522001768480",1],["9225623840963428352",1],["85070591735186378384168414392365350914",1],["21444186025748838105831020208423174144",3],["1298074214633854490655362966880256",3],["20769187434139310586179579354816512",2],["321122073756640481509376",3],["5317074243064552502155795767190618112",5],["1329227995784915914408983425418526720",1],["19342813113860729953320960",4]]]]; 
for (const [n,d,bank,B] of data){
 const P=margin(n).pool;let F=0n;for(const v of P)if(pop(v)===d)F|=v;
 const S=BigInt(bank);
 if(P.some(v=>pop(v&S)<d))throw Error("upper witness "+n);
 const rs=[...new Set(P.filter(v=>pop(v&F)<d&&pop(v&~F)<=7).map(v=>(v&~F).toString()+":"+(d-pop(v&F))))];
 const {A}=compress({f:F.toString(),rs});
 const raw=new Set(P.filter(v=>pop(v&F)<d).map(v=>(v&~F).toString()+":"+(d-pop(v&F))));
 if(B.some(([v,k])=>!raw.has(v+":"+k)))throw Error("unbacked certificate");
 const args={F:F.toString(),A:A.map(([v,k])=>[v.toString(),k]),P:P.map(v=>v.toString())};
 const r=n===35?extraModes(args,{B},d,3):one(args,{B},d);
 const e={36:[60,62],35:[59,64],33:[70,72]}[n];
 if(r.abort||r.answer!=="0"||r.base!==e[0]||pop(S)!==e[1])throw Error(JSON.stringify(r));
 console.log(n,r,pop(S));
}
```
