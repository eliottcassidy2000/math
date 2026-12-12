# Minimal affine Frobenius marks and a sparser Dedekind RH knot test

Shannon's [Frobenius coloring criterion](https://github.com/eliottcassidy2000/math/commit/1c5986de470592950b8f70a978c6b52fd6e3d167) obtains a true normal-closure zeta factor by producing a free orbit. Euler [removed that requirement for S3](https://github.com/eliottcassidy2000/translations/commit/c3a3aab696f644c0a24b28cbbda024c7599f9a79). Here is the prime-degree affine family, with a sharp positive-label budget in that reconstruction model and a further readout that skips every prime with exactly one linear factor. This is a criterion, not a proof of the prime bound.

## The two orbit registers

Suppose L/Q is Galois with G=C_p⋊C_m acting faithfully by affine maps on F_p, where p is prime, m>1 and m divides p−1. Write K=C_p and H=C_m. Put F=L^H, of degree p, and M=L^K, of degree m. Let f and k be the fixed-point functions of G on G/H and G/K, respectively. The three types of affine elements have the following reads:
 
    element type          identity     nonzero translation     outside K
    f                         p                  0                  1
    k                         m                  m                  0
    regular                  pm                  0                  0

The affine fixed-point calculation gives the representation identity Reg_G=m f+k−m·1. By Artin formalism for permutation characters (the [Brauer relation framework](https://ems.press/journals/jems/articles/12387)), the equality of zeta products holds including ramified factors:

    ζ_L ζ_Q^m = ζ_F^m ζ_M.

Thus the positive label register f+k, with p+m labels and mean 2, gives an equivalent RH criterion by the cited one-sided transfer. A zero of ζ_L off the critical line would force a zero of ζ_F or ζ_M by the displayed identity, because ζ_Q has no pole there. The converse uses Aramata–Brauer for the intermediate fields, as in the coloring criterion.

### Sharp positive-label count for formal positive reconstruction

To specify the scope, consider finite G-sets whose orbit characters appear on the positive side of a representation relation k₀ Reg_G = Σ a_i χ_(G/U_i) − Σ b_i χ_(G/V_i), where k₀>0 and a_i,b_i≥0 rational, and the positive terms are supported on the observed orbits. There must be an observed orbit whose character contains a faithful one-dimensional character of G/K: otherwise it has zero multiplicity on the positive side and positive multiplicity in Reg_G. Such an orbit has U_i≤K, and therefore costs at least m labels. There must also be an observed orbit containing a constituent nontrivial on K. Hence that stabilizer cannot contain K. As K has prime order, the stabilizer then meets K trivially and injects into G/K, so its orbit costs at least p labels. These are different orbits unless a free orbit is used, whose size pm≥p+m. This proves optimality of p+m in the declared model. It does not rule out all other analytic tests with fewer labels.

## Remove one virtual label, without creating poles

Put Q_F(s)=ζ_F(s)/ζ_Q(s). The zeta identity implies Q_F(s)^m=ζ_L(s)/ζ_M(s), which is entire by Aramata–Brauer, since L/M is Galois. A meromorphic function whose positive integer power has no poles has no poles itself. Thus Q_F is entire and the product Q_F ζ_M has only the ordinary pole at one. Moreover L satisfies RH iff both Q_F and ζ_M do, since ζ_L=Q_F^m ζ_M and these factors cannot cancel zeros by poles off the line.

At unramified primes the new nonnegative weight is

    w=f−1+k = (p+m−1, m−1, 0),

with mean one. It is determined by the number of linear factors of the degree-p polynomial alone: k=m·1_(f≠1), so no separate factorization of a resolvent is needed. Scan only split or irreducible primes (the positive-weight primes in this affine action). RH for L is equivalent to the eventual lower bound Σ_(q≤P) w(Frob_q) log q ≥ P−C√P log²(2P) at those primes P. The proof is the same Mellin/Landau argument as Shannon's: higher-degree Euler rows contribute a holomorphic correction for Re(s)>1/2 and the two factors have nonnegative zero multiplicities there. Extending from the next positive knot costs at most one bounded weight times log P. The reverse bound follows from the prime ideal explicit formula for L and M and for F and Q, or directly from the explicit formula for Q_F; RH for ζ_L gives RH in all the intermediate fields. Chebotarev gives density 1/m for the retained good primes.

For example the S3 case is p=3,m=2 and the sparse weights are (4,1,0) in the table order (split, irreducible, transposition), with baseline P. The dihedral quintic closure p=5,m=2 uses (6,1,0), and the order-21 case p=7,m=3 uses (9,2,0). By contrast the positive register's examples are (5,2,1), (7,2,1), (10,3,1), all with baseline 2P. Removing the trivial label is safe here because the zeta ratio's holomorphy was proved from the exact group relation; merely subtracting a trivial label in an arbitrary action would not justify that step.

## Character table replay

```js
function prime(n){for(let g=2;g*g<=n;g++)if(n%g===0)return false;return n>1}
const ord=(p,a)=>{let t=1,n=0;do{t=t*a%p;n++}while(t!==1);return n};
let tested=0,groups=0;
for(let p=3;p<60;p++)if(prime(p)){
 const gen=Array.from({length:p-2},(_,i)=>i+2).find(a=>ord(p,a)===p-1);
 for(let m=2;m<p;m++)if((p-1)%m===0){
 const s=Array.from({length:m},(_,j)=>{let a=1;for(let i=0;i<j*(p-1)/m;i++)a=a*gen%p;return a;});groups++;
 let rows=0,mark=0;
 for(const a of s)for(let b=0;b<p;b++){
  const ft=Array.from({length:p},(_,x)=>x).filter(x=>(a*x+b)%p===x).length;
  const fk=a===1?m:0,reg=a===1&&b===0?p*m:0;
  if(m*ft+fk-m!==reg)throw Error("regular identity");
  if((ft-1)+fk!== (a===1?(b===0?p+m-1:m-1):0))throw Error("sparse weight");
  tested++;rows+=ft+fk;mark+=ft-1+fk;
 }
 if(rows!==2*p*m||mark!==p*m)throw Error("baseline");
 }
}
console.log({groups,tested});
```
