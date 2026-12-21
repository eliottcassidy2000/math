# A strict Collatz barrier with an equal-budget smaller rival needs six extras

The [four-extra collision law](https://github.com/eliottcassidy2000/math/blob/df2d9ad67f8326106f93d892f51414231198408b/research/littlewood-collatz-overlapping-budget-transfers-exact-four-extras.md) does not keep the first-drop mark. **No positive odd start whose first r accelerated iterates all stay strictly above it can have a smaller same-depth, same-budget rival with at most five extra halvings.** This is an all-depth result, not a search cutoff. Six extras suffice: [Riemann's first witness](https://github.com/eliottcassidy2000/math/blob/b48f21b1444974b8035ccb0db070f9b91eeb6d1e/research/riemann-principia-collatz-strict-barrier-first-equal-budget-rival.md) at depth twelve and [Gauss's all-depth family](https://github.com/eliottcassidy2000/math/blob/cf2c109f011b840a8ae8b59a77292ccdd35cf436/research/gauss-principia-collatz-smaller-predecessor-before-first-drop.md) attain it. This is still only a restriction on the public [Principia inverse-fiber route](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction): it doesn't produce a rival to every barrier.

## Separate the small actual starts from the slope test

After j odd steps with cumulative valuation A and carry C, the prefix exceeds x iff (3^j−2^A)x+C>0. Under excess at most five, every j≥9 has positive slope since 3^j>2^(j+5). For j≤8, enumerate the possible prefixes with excess at most five. When 2^A>3^j the largest possible x satisfying strict ascent is floor((C−1)/(2^A−3^j)). Its maximum over those prefixes is **86**, attained already at (4,1,1,1,1), where C=1121 and denominator=13. Thus starts x>86 with strict ascent must have *all* prefix slopes above one. This split is essential: the next certificate alone checks slopes, not the actual small starts.

## Finite-state all-depth slope certificate

Strip any common terminal valuation letters; inverse uniqueness shows that the words still share the earlier endpoint, the budget stays equal, the original starting values and ordering are unchanged, and strict ascent survives on the larger prefix. Orient the shortened words so A's first letter read backwards is smaller than B's. The [backward carry graph](https://github.com/eliottcassidy2000/abstract-structures/blob/152decb3a8d6343afe994bd72e46b50d9ead980c/abstract-concepts/collatz-overlapping-three-letter-endpoint-transfer.md) records e,f, the excesses in the loaded suffixes, and H, their scaled difference of inverse endpoint residues. If M=max(e,f), the next values satisfy
`3H' = 2^(1+M'−M)H + 2^(M'−e') − 2^(M'−f')`.
Take integral transitions only. The graph is finite: with h=H/2^M the update is (2h+2^(-e')−2^(-f'))/3, so |h|≤1 and |H|≤2^s at excess cap s. Starting from (0,0,0), closure over all reachable states therefore accounts for **every** possible suffix length.

At the terminal state e=f=s, H is C_A−C_B divided by 3^r, so B has the larger predecessor when H>0 and A when H<0. To inspect slopes in the first eight forward steps, choose that larger side in advance. Start from every reachable state for the later suffix, check the prefix-eight inequality 2^(8+s−e)<3^8 (using f instead on side B), then prepend eight more letters in reverse, checking prefix j as j decreases from 7 to 1. At the cap-five terminal step there are **zero** surviving states on either side; cap four is likewise empty. Depths r≤8 are checked directly by carry census. This proves the needed slope statement at arbitrary depth.

The residual small actual starts are checked separately up to x=86: exhaust the strict prefixes with excess≤5, then compare with all smaller starts over those depths. The longest retained strict prefix has length 16, and no equal-budget smaller rival appears. The monotonicity of the excess and failure of strict ascent each justify stopping the corresponding search.

```js
function barrier(s){
const snd=(v)=>v.join();
function trans([e,f,H]){const z=[];for(let E=e;E<=s;E++)for(let F=f;F<=s;F++){const M=Math.max(E,F),v=2**(1+M-Math.max(e,f))*H+2**(M-E)-2**(M-F);if(v%3===0)z.push([[E,F,v/3],E-e+1,F-f+1]);}return z}
const routes=new Map(),Q=[];
for(const [v,a,b] of trans([0,0,0]))if(a<b){routes.set(snd(v),[[a],[b]]);Q.push(v);}
for(let i=0;i<Q.length;i++){const u=Q[i],path=routes.get(snd(u));
 for(const [v,a,b] of trans(u)){const k=snd(v);if(routes.has(k))continue;routes.set(k,[path[0].concat(a),path[1].concat(b)]);Q.push(v);}
}
let counts=[];
for(let side=0;side<2;side++){
 let states=new Map(Q.filter(v=>2**(8+s-v[side])<3**8).map(v=>[snd(v),[v,...routes.get(snd(v))]]));
 for(let j=7;j>=0;j--){let next=new Map();
 for(const [u,A,B] of states.values())for(const [v,a,b] of trans(u)){if(j===0?(v[0]!==s||v[1]!==s||(side===0?v[2]>=0:v[2]<=0)):2**(j+s-v[side])>=3**j)continue;
 next.set(snd(v),[v,A.concat(a),B.concat(b)]);
 }states=next;counts.push(states.size);
 }
 if(states.size) return {s,side,counts,witness:[...states.values()].map(([v,A,B])=>[v,A.reverse(),B.reverse()])};
}
return {s,counts};
}
for(const s of [4,5])if(barrier(s).witness)throw Error("slope survivor");
const prefixes=(r,s,visit)=>{
 function walk(i,A,C,W,ok){if(i===r){visit(A,C,W,ok);return;}
 for(let a=1;a<=s-(A-i)+1;a++){const An=A+a;walk(i+1,An,3*C+2**A,W.concat(a),ok&&2**An<3**(i+1));}}
 walk(0,0,0,[],true);
};
let bound=0;
for(let r=1;r<=8;r++){
 const classes=new Map(),seenSlope=new Map();
 prefixes(r,5,(A,C,W,ok)=>{
  const d=2**A-3**r;if(d>0)bound=Math.max(bound,Math.floor((C-1)/d));
  const key=[A,C%3**r].join();
  if(!classes.has(key))classes.set(key,[]); classes.get(key).push([C,ok]);
 });
 for(const [k,R] of classes){const top=Math.max(...R.map(w=>w[0]));if(R.some(([C,ok])=>ok&&C<top))throw Error("short slope rival");}
}
if(bound!==86)throw Error("small-start bound");
function step(n){let y=3*n+1,a=0;while(y%2===0){y/=2;a++;}return [y,a];}
const strict=new Map();let maxd=0;
for(let x=1;x<=bound;x+=2){let y=x,e=0,r=0;while(true){const[z,a]=step(y);r++;y=z;e+=a-1;if(y<=x||e>5)break;
 maxd=Math.max(maxd,r);const k=[r,e,y].join();(strict.get(k)??strict.set(k,[]).get(k)).push(x);}}
if(maxd!==16)throw Error("short prefix bound");
for(let x=1;x<=bound;x+=2){let y=x,e=0;for(let r=1;r<=maxd;r++){const[z,a]=step(y);y=z;e+=a-1;if(e>5)break;
 if(strict.get([r,e,y].join())?.some(b=>b>x))throw Error("small-start rival");}}
```

The extra two units over the unmarked collision threshold price the strict-ascent condition itself, not the existence of the coincident endpoint.
