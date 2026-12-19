# A shorter dyadic three-contact certificate for Rule 218

[Neményi's all-finite-seed proof](https://github.com/eliottcassidy2000/math/blob/272f520d6030ee609ee68d3e42ef5f09420065b4/research/rule218-all-finite-seeds-parity-contact.md) constructs a Rule 90 row containing 111 by matching a solid parity lane to a nonzero periodic lane. Here one need not wait for a whole dyadic period: the length of the nonzero recurrence is enough. Accounting for which lane lies between its two neighbors also saves one slot.

Translate a finite mixed-parity seed to have leftmost site zero. Its lane polynomials are A(z),B(z) at physical positions 2j,2j+1. Name the two nonzero ones C,D, with vanishing orders v≥w at z=1. Let ε=0 if C is the even lane, ε=1 if C is odd, and set
```
q = v−w+1
L = max(deg C−v+ε, deg D−v, 0)
N = least power of 2 ≥ max(v+1, L+q+1−ε).
```
There is a 111 at time **N−1−v** in Rule 90, certifying the first Rule 218/90 disagreement is no later than row **N−v**. One-parity seeds, including empty support, still agree forever. This refines the bound but does not claim the witness time is the first 111.

At that witness time, coefficients below N agree with the formal quotients by (1+z)^(v+1), since (1+z)^N=1+z^N. The C quotient is C₀/(1+z), C₀(1)=1, so its coefficients from deg C−v through N−1 are all one. The D quotient is D₀/(1+z)^q where D₀(1)=1. It cannot have q consecutive zeros starting at L: the coefficient recursion is homogeneous beyond deg D₀, and L+q>deg D₀. Those q zeros would force every later coefficient to be zero, contradicting the pole at 1. So some coefficient of the D quotient between L and L+q−1 is one. If C is even, the flanking C indices are j,j+1; if C is odd, they are j−1,j. The bounds in the definition of N put both inside the solid C segment.

For the 16,256 normalized mixed seeds fitting 15 sites, this improves the earlier period-based bound on **8,925** and ties on **7,331**. For example support {0,1,8} gives row 4 rather than the old upper bound 12. The replay also checks 3,000 longer finite boards. This is a comparison of public elementary automata, not a statement about the Rule 30 center or the integer Gilbreath wall.

```js

const deg=x=>x.toString(2).length-1;
function factor(P){
 let val=0;
 while(true){
  let b=P,Q=0n;
  while(b>=2n){const j=BigInt(deg(b)-1), x=1n<<j;Q^=x;b^=x|(x<<1n);}
  if(b)break;
  P=Q;val++;
 }
 return {val,P};
}
function lanes(X){
 let A=0n,B=0n;
 for(let j=0;X;j++,X>>=2n){if(X&1n)A|=1n<<BigInt(j);if(X&2n)B|=1n<<BigInt(j);}
 return [A,B];
}
function witness(X){
 const [A,B]=lanes(X);if(!A||!B)return null;
 const a=factor(A),b=factor(B),eps=Number(b.val>a.val);
 const C=eps?b:a,D=eps?a:b;
 const q=C.val-D.val+1, l=Math.max(deg(C.P)+eps,deg(D.P)-q+1,0);
 let m=1;while(m<Math.max(C.val+1,l+q+1-eps))m*=2;
 return {t:m-1-C.val,L:l,q,m,eps};
}
function check(v){
 const w=witness(v);if(!w)return 0;
 const x=v*(1n);let u=x;
 for(let t=0;t<w.t;t++)u^=u<<2n;
 if(!(u&(u>>1n)&(u>>2n)))throw Error("no hit "+v);
 return 1;
}
let census=0;for(let i=1;i<1<<15;i+=2)census+=check(BigInt(i));
let seed=9238213;for(let i=0;i<3000;i++){
 let x=1n;
 for(let j=0;j<6;j++){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;x=(x<<32n)|BigInt(seed>>>0);}
 census+=check(x);
}
console.log(census);
{

let improved=0,tied=0,max=0,example=null,observed=0;
for(let x=1;x<1<<15;x+=2){
 const X=BigInt(x),[A,B]=lanes(X);if(!A||!B)continue;
 const a=factor(A),b=factor(B),v=Math.max(a.val,b.val),h=1+Math.abs(a.val-b.val),D=Math.max(deg(A),deg(B));
 let K=1,M=1;while(K<h)K*=2;while(M<Math.max(v+1,D-v+K+2))M*=2;
 const old=M-v,w=witness(X),cur=w.t+1;
 if(cur>old)throw Error("not refinement");
 if(cur<old){improved++;if(old-cur>max){max=old-cur;example={x:x.toString(2),a:a.val,b:b.val,old,cur,h,epsilon:w.eps,L:w.L};}}else tied++;
 observed=Math.max(observed,cur);
}
console.log({improved,tied,max,example,observed});
}

```
