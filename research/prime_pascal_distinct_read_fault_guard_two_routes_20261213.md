# A distinct-read prime-field fault guard has only two routes

The [minimum witness and fatal-erasure formulas](https://github.com/eliottcassidy2000/math/commit/ba24a8ea764513c38270677de289b5f83c608d18) explain why the ternary cutoffs H=4 and H=5 have the same weakest erasures but different minimum robust banks. In the one-read-per-residue setting the [general weighted fault fold](https://github.com/eliottcassidy2000/math/commit/423ea8902b818a56edbb3966174ca3155e9bfde6) collapses to a closed two-route formula. This works for forbidden sites and arbitrary nonnegative prices, including nongraphic cutoffs.

Let P=p^m, M=P/p, t=floor((H−1)/M)≥1, J=H−tM. This assumes the largest digit is actually used. There is a trusted 1 at (x,b)=(0,0) and at most one candidate zero read at each of the other sites. Want k=e+1 disagreements with promised zeros from every feasible rival with the trusted pin. Let A_l be the sum of the l cheapest permitted prices on the other p−1 sites of the trusted lane, or infinity if too few exist. At each **other** lane x, give the lower code C(M,J) one optional read priced at the sum of that lane's t+1 cheapest prices, infinity if absent. Let B be the minimum cost of a one-disagreement guard in this lower code at its nonzero pin. This is exactly the [ordinary dual-word guard](https://github.com/eliottcassidy2000/math/commit/ae6f94d705a0ba7fbc0b485aa21986b3bf5bedac), with no extra reads at the pin.

**Exact answer: min(A_(k+t), A_(k+t−1)+B).**

## Proof

In the trusted lane the polynomial has constant coefficient 1. The completely zero leading-coefficient word g=0 is feasible. It allows that lane's degree-(t−1) polynomial to vanish at any t−1 of the purchased sites, and all ordinary lanes can be zero. Thus every guard buys at least k+t−1 trusted-lane reads. Buying k+t suffices on its own because even a degree-t polynomial has at most t roots.

Now buy exactly k+t−1 there. If g(0)=0, or if fewer than t of those reads vanish, the guard already succeeds. To make all t vanish, choose t of the read digits and form the unique degree-t polynomial with those roots and constant value 1. Its leading coefficient γ is nonzero and possible, since constants are in C(M,J). At that γ, the trusted lane contributes only k−1. Thus the other lanes must supply a disagreement for every g with this γ. Such g have exactly the support family of every g with nonzero value at zero, by scalar multiplication. This requirement is also sufficient for every possible γ.

At an ordinary lane, g(x)=0 can hide all reads; if g(x) is nonzero then the lower coefficients are free and place t roots on any t requested nonzero digits or on any available digits including zero. Precisely t+1 or more bought reads guarantee a disagreement, independent of the nonzero coefficient. The low-coefficient choices in distinct lanes are independent, so buying fewer than t+1 in a lane cannot combine with choices elsewhere to help. Buying more than t+1 cannot help with the residual quota one. All candidate choices inside the special lane of each given size have the same feasibility, so the cheapest prices are optimal.

## Consequences

With the whole residue set available at unit price and no same-residue copies, for k<p−t the answer is k+t. For k=p−t, the only possible route buys all p−1 trusted-lane neighbors plus (t+1) times the optimal lower one-hit count; feasibility fails if that lower guard is impossible. For larger k even the zero leading-coefficient witness prevents a guard.

At p=3, P=9, H=4 and 5, t=1 and the lower cutoffs are J=1 and 2. At one fault, both must buy the same two trusted-lane neighbors, but their lower one-hit costs are one and two. Expanding those lanes twice gives 2+2=4 versus 2+4=6. This explains the identical fatal single erasures. At nonuniform prices the indirect route can win even with no errors: take p=5, P=25, H=6, and put two trusted-lane offers at prices 1 and 100 and two offers in another single lane at price 1 each. The direct route costs 101, the indirect route costs 3.

For a fully stocked original bank, suppose r_* erasures of **lower lanes** are first fatal to its lower one-hit guard, counting r_*=0 if already impossible. To disable a lower lane requires p−t physical erasures among its p sites. The first fatal erasure size at the top (when a guard starts feasible) is the smaller of p+1−k−t and p−k−t+(p−t)r_*: either erase enough special sites that even the indirect route lacks the minimum count, or leave exactly the minimum and kill the lower guard. No assertion here forces a prime input or an integer comparison sign.

## Replay

The following compares the reduced objective to the independent general two-quota dynamic program on 324 weighted/partly unavailable ternary cases, then checks the price-3 indirect route.

```js
function solver(p,P,H,W,K) {
 const I=Infinity;
 const nums=Array.from({length:K+1},(_,i)=>i);
 const vals=Array.from({length:p},(_,i)=>i);
 const ks=()=>nums.map(()=>I);
 const plus=(A,B)=>nums.map(k=>Math.min(...nums.slice(0,k+1).map(i=>A[i]+B[k-i])));
 const options=(profiles,fn)=>{
  const xs=[];
  function go(i,z){if(i===profiles.length){fn(xs,z);return}
   for(const c of nums)if(isFinite(profiles[i][c])){
    xs[i]=c;go(i+1,z+profiles[i][c]);
   }
  }go(0,0);
 };
 const build=(P,H,W)=>{
  if(H===0)return k=>k[0]===0?0:I;
  if(P===1)return k=>k[0]===0?W[0][Math.max(...k)]:I;
  const q=P/p;
  const lane=i=>vals.map(b=>W[i+b*q]);
  if(H<=q)return build(q,H,Array.from({length:q},(_,i)=>lane(i).reduce(plus)));
  const t=Math.floor(H/q),r=H%q;
  const N=[nums.map(a=>a?I:0)];
  for(let i=1;i<q;i++){
   const T=ks();
   options(lane(i),(x,z)=>{
    const a=x.slice().sort((a,b)=>a-b).slice(0,p-t).reduce((a,b)=>a+b,0);
    const h=Math.min(K,a);if(z<T[h])T[h]=z;
   });
   for(let a=K-1;a>=0;a--)T[a]=Math.min(T[a],T[a+1]);
   N.push(T);
  }
  const specials=[];
  options(lane(0),(x,z)=>{
   const D=vals.map(()=>vals.map(()=>I));
   for(const a of vals)for(const g of vals){
    for(let v=0;v<p**(t-1);v++){
     const w=[];let n=v;for(let j=1;j<t;j++){w[j]=n%p;n=Math.floor(n/p);}
     const cost=vals.reduce((sum,b)=>{
      const y=a+g*b**t+w.reduce((s,c,j)=>s+c*b**j,0);
      return sum+(y%p?x[b]:0);
     },0);
     if(cost<D[a][g])D[a][g]=cost;
    }
   }
   specials.push([D,z]);
  });
  const downstream=build(q,r,N), memo=new Map();
  return k=>{const key=k.join();if(memo.has(key))return memo.get(key);let best=I;
   for(const [D,z]of specials){
    if(z>=best)continue;
    const k2=vals.map(g=>Math.max(0,...vals.map(a=>k[a]-D[a][g])));
    best=Math.min(best,z+downstream(k2));
   }
   memo.set(key,best);return best;
  };
 };
 return build(P,H,W);
}

function reduced(p,P,H,k,price) {
 const q=P/p,t=Math.floor((H-1)/q),J=H-t*q;
 if(!t)throw Error("requires essential split");
 const lane=i=>Array.from({length:p},(_,b)=>price[i+b*q]).sort((a,b)=>a-b);
 const sum=(A,n)=>n>A.length?Infinity:A.slice(0,n).reduce((s,c)=>s+c,0);
 const A=Array.from({length:p-1},(_,i)=>price[(i+1)*q]).sort((a,b)=>a-b);
 const costs=Array.from({length:q},(_,i)=>i?sum(lane(i),t+1):Infinity);
 const B=costs.map(c=>[0,c]);
 const lower=solver(p,q,J,B,1)(Array.from({length:p},(_,i)=>i===1?1:0));
 return Math.min(sum(A,k+t),sum(A,k+t-1)+lower);
}
const P=9,p=3,K=3;
for(let H=4;H<=9;H++)for(let seed=0;seed<18;seed++){
 const A=Array.from({length:P},(_,i)=>!i||(i+3*seed)%7===0?Infinity:1+((13*i+seed*seed)%17));
 const W=A.map(a=>[0,a,Infinity,Infinity]);
 const F=solver(p,P,H,W,K);
 for(let k=1;k<=K;k++)if(reduced(p,P,H,k,A)!==F([0,k,0]))throw Error("restricted test");
}
const v=Array(25).fill(Infinity);v[5]=1;v[10]=100;v[1]=1;v[6]=1;
if(reduced(5,25,6,1,v)!==3)throw Error("cheaper indirect route");

```
