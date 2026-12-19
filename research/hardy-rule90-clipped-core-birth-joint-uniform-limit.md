# Rule 90 clipped-core births: a three-coordinate limit

For the singleton Rule 90 orbit, choose uniformly among the **distinct nonfull, two-sided clipped cores first born at times T in [P,2P)**, with P=2^n. This is uniform on cores, not population-weighted time. Let B=2P−T, p be the least power of two >=B, b=log₂ p, and h the occupied diameter of the core in half-lattice coordinates. Then

    (b/n, B/p, h/P) → Uniform[0,1] × Uniform[1/2,1] × Uniform[1,2],

with independent coordinates. The joint convergence error for bounded Lipschitz test functions is O(1/n). Thus the physical core width divided by 2P stays spread across [1,2], even though its birth time divided by P concentrates at 2. The [leading-ones birth clock](https://github.com/eliottcassidy2000/abstract-structures/blob/82205c14adc9b8c2fa79528369a835e64212ed11/abstract-concepts/rule90-clipped-core-leading-ones-birth-clock.md) gives the first-coordinate marginal; retaining the two clipped ends supplies the additional coordinates.

## Exact discrete law

By the [two-sided gap classification](https://github.com/eliottcassidy2000/math/blob/c3e9ebaae28d0fa4d086d0afe8ea8c8b4f9923ef/research/hardy-rule90-entire-affine-deficit-logarithmic-evaluator.md), at this scale a core with boundary gap B has first birth T=2P−B and diameter

    h=P+p−B+jp,     0<=j<=P/p−2.

Thus for fixed p>1 the B values are exactly p/2+1,...,p, and each has precisely P/p−1 choices of j. For p=1 there is just B=1. The total block count is nP/2: b=0 contributes P−1 and each b=1,...,n−1 contributes (P−2^b)/2. Consequently Pr(b=0)=2/n−2/(nP), while Pr(b)=1/n−2^b/(nP) on the other levels. The total variation distance from a uniform grid of n levels is O(1/n).

Conditioned on a level b>0, B/p is exactly uniform on the right-endpoint grid of mesh 1/p in [1/2,1]. Conditioned on B as well, h/P is uniform on a grid that differs from a uniform mesh of [1,2] by O(p/P) in a quantile coupling. More concretely, assign consecutive equal intervals of [1,2] to the j values in order: each assigned point is within 2p/P of its target. Thus independent continuum choices for the last two coordinates can be coupled to the discrete ones with average error O((1/n)sum_b(2^-b+2^b/P))=O(1/n), allowing bounded loss at b=0. The limit and its independence follow.

## Check all 4,097 cores in the first nine blocks

~~~js


function boundary(T){
 const info=new Map();let row=1n,D=2*T+1;
 for(let t=0;t<=T;t++){
  const inds=[];for(let i=0;i<=2*t;i++)if(row>>BigInt(i)&1n)inds.push(i);
  const get=(x,w)=>{let z=info.get(x);if(!z){z={x,w,L:-1,R:-1,full:false};info.set(x,z);}return z;};
  get(row,2*t+1).full=true;
  for(let i=1;i<inds.length;i++){
    const x=row>>BigInt(inds[i]);get(x,2*t-inds[i]+1).L=Math.max(get(x,2*t-inds[i]+1).L,inds[i]-inds[i-1]-1);
    const j=inds.length-i-1,y=row&((1n<<BigInt(inds[j]+1))-1n);
    get(y,inds[j]+1).R=Math.max(get(y,inds[j]+1).R,inds[j+1]-inds[j]-1);
  }
  row=(row<<2n)^row;
 }
 let A=0,I=1,max=0,who=[];
 for(const z of info.values())if(z.full){A++;I+=1-z.w;}else{
 I+=z.L+z.R+2;
 const cut=z.w+z.L+z.R+1;if(cut>max){max=cut;who=[];}
 if(cut===max)who.push(z);
 }
 return {T,D,A,I,max,who:who.slice(0,5).map(z=>({...z,x:z.x.toString(2)})),num:info.size,profiles:[...info.values()]};
}


let total=0;
for(let n=1;n<=9;n++){
 const P=2**n,z=boundary(2*P-1).profiles;
 const obs=z.filter(x=>!x.full&&x.L>=0&&x.R>=0&&(x.w-1)/2>=P);
 if(obs.length!==n*P/2)throw Error("count");
 const by=new Map();
 for(const x of obs){
  const r=(x.L+1)/2,h=(x.w-1)/2;
  if(!by.has(r))by.set(r,[]);
  by.get(r).push(h);
 }
 for(let r=1;r<=P/2;r++){
  const p=2**Math.ceil(Math.log2(r)),go=Array.from({length:P/p-1},(_,j)=>P+p-r+j*p);
  if(go+""!==by.get(r).sort((a,b)=>a-b)+"")throw Error("profile");
  total+=go.length;
 }
}
if(total!==4097)throw Error("total");
~~~

This limiting law concerns public finite pattern counts, not the Rule 30 stationary sequence or Gilbreath's integer wall.
