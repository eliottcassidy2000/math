# Sharp all-depth intercepts at rate 13/6 by terminal-initialized phase folding

Combine [Cauchy's complete 12-digit minimax sweep](https://github.com/eliottcassidy2000/math/commit/13d391c05cb1339e8c87be4e31cfa9163e22b83f), [Kaczynski's exact-horizon componentwise phase fold at 11/5](https://github.com/eliottcassidy2000/math/commit/01643ab0c6f485f3711262accfd87d7c5be32257), and [our exact residue-terminal intercept test](https://github.com/eliottcassidy2000/math/commit/691947ded1649f3635c121883a69f1a85589f50e). The two intercepts are now **optimal at the faster 13/6 slope**:

    D_h(y) <= floor((13h+20)/6)    ordinary;
    T_h(y) <= floor((13h+24)/6)    preserve the unit.

The plus-rail witnesses at h=10 (y=28267 modulo 59049, D_10=25) and h=6 (y=2023 modulo 2187, T_6=17) force 20 and 24, respectively. Cauchy's previous intercepts 24 and 26 are strictly improved. This does not establish that 13/6 is the globally minimal feasible slope.

## Exact-horizon state

Use the negative-magnitude reverse block (2^a y+1)/3; negate the residue to switch to the plus rail. Let p=3^12, q=p/3, P=2q. Use normalized budget 6a−13 per block. For a unit x mod p define
    F(V)(x)=min_a (6a−13 + max(V(z),V(z+q),V(z+2q))),
where a>=1 is legal, z=((2^a x+1) mod p)/3 is a unit modulo q. Including a full unit-circle period suffices since any later offset has a strictly cheaper copy. Cauchy's winding sweep computes F exactly. It is componentwise monotone.

Initialize NOT at zero horizon, but at h=11 with the exact ordinary or final-unit optimum table, converted to charge 6*D_11−143 or 6*T_11−143. The terminal read is genuinely exact at this memory depth. Set Q_(h+1)=F(Q_h) without clipping any negative entries. For a specified actual unit endpoint Q_h(x) is an upper bound on the optimal normalized transport charge, because the next residue is one of the three allowed lifts. Choosing minimizing a then repeating gives an actual inverse word. (The worst lift need not actually occur; this only makes the bound stronger in scope.)

The exact comparison:
- retain the entire unit-preserving vector Q_72. At Q_84 every coordinate is <= Q_72 and the maximum charge through h=84, including the exact short-prefix tables, is 24.
- retain the entire ordinary vector Q_129. At Q_135 every coordinate is <= Q_129 and the maximum charge through h=135 is 20.

By monotonicity of F, the same componentwise inequality holds after any further number of steps. Therefore later depths fold down by 12 (unit) or 6 (ordinary) until covered by these finite bounds. The horizon-specific terminal cost is essential: a single clipped invariant V loses the terminal offset. The method is an upper certificate valid even under adversarial unseen digits, with no extrapolation from the sequence of scalar maxima.

## Exact replay

```js
const k=12,n=13,d=6,p=3**k,q=p/3,P=2*q;
let Y=new Int32Array(P),y=1;
for(let j=0;j<P;j++){Y[j]=y;y=2*y%p}
let Z=[],J=[];
for(let j=1;j<P;j+=2){let z=((Y[j]+1)/3)%q;if(z%3){Z.push(z);J.push(j)}}
let zs=new Int32Array(Z),js=new Int32Array(J),A=new Int32Array(P);A.fill(1e9);
function direct(unit){
 let old=unit?new Uint8Array([255,0,0]):new Uint8Array([0]),vals=[];
 for(let h=1;h<=11;h++){
  let m=3**(h+(unit?1:0)),P=2*m/3,a=new Uint8Array(m);a.fill(255);
  let y=1,best=1e9,max=0;
  for(let j=2*P;j>=0;j--){
   if(j<P){a[y]=best-j;max=Math.max(max,best-j);}
   if(j%2===1){let z=((y+1)/3)%old.length,v=old[z];if(v!==255)best=Math.min(best,j+v);}
   y=(y+(y&1)*m)/2;
  }
  if(!unit&&h===10&&a[(m-28267)%m]!==25)throw Error("ordinary sharpness");
  if(unit&&h===6&&a[(m-2023)%m]!==17)throw Error("unit sharpness");
  vals.push(max);old=a;
 }
 return {old,vals};
}
function step(V,W){
 let best=1e9;
 for(let i=0;i<zs.length;i++){
  let z=zs[i],j=js[i],v=Math.max(V[z],V[z+q],V[z+2*q])+j*d;
  A[j]=v;if(v<best)best=v;
 }
 best+=P*d;let max=-Infinity,min=Infinity;
 for(let j=P-1;j>=0;j--){
  let x=Y[j],v=best-j*d-n;
  if(v<-32768||v>32767)throw Error("overflow");
  W[x]=v;max=Math.max(max,v);min=Math.min(min,v);
  if(A[j]<best)best=A[j];
 }
 return {max,min};
}
for(const unit of [true,false]){
 let {old,vals}=direct(unit),V=new Int16Array(p),W=new Int16Array(p);
 for(let x of Y)V[x]=6*old[x%old.length]-13*11;
 let max=Math.max(...vals.map((v,i)=>6*v-13*(i+1)));
 const [lo,hi,cap]=unit?[72,84,24]:[129,135,20];
 let checkpoint;
 for(let h=12;h<=hi;h++){
  let a=step(V,W);[V,W]=[W,V];max=Math.max(max,a.max);
  if(h===lo)checkpoint=Int16Array.from(V);
 }
 for(let x of Y)if(V[x]>checkpoint[x])throw Error("phase fold");
 if(max!==cap)throw Error("sharp maximum");
 console.log({unit,lo,hi,max});
}
```

The terminal options apply to actual positive shared endpoints: differences shrink in 3-adic valuation by one each odd inverse, so congruence modulo 3^h guarantees a common legal word, and the extra digit modulo 3^(h+1) guarantees a common final unit. Every inverse is positive on the appropriate rail. The bound concerns elapsed shortcut steps, NOT an internal height ballot or proof of Collatz.

Concept routes: the complete minimax odd-table circulation from Cauchy is combined with Kaczynski's componentwise horizon domination, keeping the entire named vector instead of scalar values; terminal initialization is the exact same finite-address accounting that makes the 11/5 intercept sharp. No independent periodicity assumption or numerical analogy is used.
