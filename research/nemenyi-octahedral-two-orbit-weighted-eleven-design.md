# Two weighted cube-rotation orbits give exact strength eleven on 48 points

The [equal-weight 48-point nine-design](shannon-octahedral-paired-orbits-degree-nine-exact-design.md) is unique in its class and [cannot reach degree ten](weil-octahedral-two-orbit-nine-design-uniqueness-and-degree-ten-obstruction.md). Allowing unequal **orbit masses**, while keeping point weights constant within each orbit, gives an exact **strength-eleven cubature** on 48 points. It is unique up to reflection within this same two-free-orbit class at strength ≥10, and fails at degree 12. This is a weighted cubature measure, not a 48-point equal-weight spherical design.

In cube coordinates put P=x²y²+x²z²+y²z² and R=x²y²z², and let J be xyz times the Vandermonde in x²,y²,z². The all-even invariant moments through degree eleven are spanned by 1,P,R,P²,PR: invariant averaging makes the squared coordinates symmetric, and their sum is one. The remaining all-odd averaged polynomial is alternating in the squared coordinates after dividing by xyz. Therefore it is divisible by J, and through degree eleven only its constant multiple survives on the sphere. Other exponent parities vanish already under the even sign subgroup. On the unit sphere the required moments are E P=1/5, E R=1/105, E P²=1/21, E PR=1/385 and E J=0.

## Solve the even moments and match the signed one

Write μ=1/5, ρ=1/105 and v=4/525. The two P-values must be μ−a and μ+b with a,b>0; their masses are b/(a+b) and a/(a+b), and the variance condition is ab=v. Since R is affine in P on a two-point measure and Cov(P,R)/v=1/11, its two values are ρ−a/11 and ρ+b/11.

Let
$$
D(P,R)=P²-4P³+(18P-4)R-27R²,\qquad
F(z)=(ρ+z/11)D(μ+z,ρ+z/11)=\sum_{j=0}^{4} c_j z^j.
$$
These are the discriminant of the cubic of squared coordinates, and the squared chiral moment. Give the two orbits opposite signs of J. Cancellation of the **weighted** J requires b² F(−a)=a² F(b). Expanding, the c₂ term cancels, and the difference factors as
$$
(a+b)[(b-a)(c_0-v²c_4)-v c_1-v²c_3].
$$
The exact quotient is
$$
b-a=\frac{v c_1+v²c_3}{c_0-v²c_4}=-\frac{16}{1815}.
$$
Hence a=(√((16/1815)²+4v)+16/1815)/2, and b=a−16/1815. The masses are approximately 0.4747837782 and 0.5252162218. The two sets of squared coordinates are the roots of X³−X²+(μ+z)X−(ρ+z/11) with z=−a,b.

The exact interval 918060/10⁷<a<918062/10⁷ makes P,R,D positive at both choices (rational replay below), so each cubic has three distinct real positive roots. Indeed with two negative roots −u,−v and sum one, P would be uv−(u+v)(1+u+v)<0. Thus both orbits are free with 24 points, and either chirality is available. The opposing assignments of chirality differ by reflecting the whole bank. The unique quadratic solution for a proves uniqueness in this fixed symmetry class.

## Even obstruction at degree twelve

The two-atom measure forces E R²=ρ²+v/121. The sphere instead requires E R²=1/5005; the deficit is exactly **32/693693**. Thus there is no strength-twelve measure of the stated two-orbit form. Weighting lets the earlier degree-ten discriminant obstruction disappear, but the quadratic relation among the two features now leaves a degree-twelve obstruction. This separates the orbit weights, the signed ninth mark, and the even twelfth mark.

## Exact arithmetic replay

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const R=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g];};
const ad=([a,b],[c,d])=>R(a*d+b*c,b*d);
const mt=([a,b],[c,d])=>R(a*c,b*d);
const nt=([a,b])=>[-a,b];
const dv=([a,b],[c,d])=>R(a*d,b*c);
const mi=(a,b)=>ad(a,nt(b)), num=([a,b])=>Number(a)/Number(b);
const pa=(...ls)=>Array.from({length:Math.max(...ls.map(x=>x.length))},(_,i)=>ls.reduce((s,l)=>ad(s,l[i]??R(0)),R(0)));
const pm=(a,b)=>{const v=Array.from({length:a.length+b.length-1},()=>R(0));a.forEach((x,i)=>b.forEach((y,j)=>{v[i+j]=ad(v[i+j],mt(x,y));}));return v;};
const sc=(c,p)=>p.map(a=>mt(c,a));
const P=[R(1,5),R(1)],T=[R(1,105),R(1,11)];
const disc=pa(pm(P,P),sc(R(-4),pm(pm(P,P),P)),pm(pa(sc(R(18),P),[R(-4)]),T),sc(R(-27),pm(T,T)));
const F=pm(T,disc),v=R(4,525), vv=mt(v,v);
const z=dv(ad(mt(v,F[1]),mt(vv,F[3])),mi(F[0],mt(vv,F[4])));
const defect=mi(R(1,5005),ad(R(1,11025),dv(v,R(121))));
const aL=R(918060,10000000),aU=R(918062,10000000);
const f=a=>mi(mt(a,ad(a,z)),v);
if(f(aL)[0]>=0n||f(aU)[0]<=0n)throw Error('quadratic interval');
const bL=ad(aL,z), bU=ad(aU,z);
for(const [l,h] of [[nt(aU),nt(aL)],[bL,bU]]){
 const pl=ad(R(1,5),l), pu=ad(R(1,5),h);
 const rl=ad(R(1,105),dv(l,R(11))),ru=ad(R(1,105),dv(h,R(11)));
 const lin=mi(mt(R(18),pl),R(4));
 const low=pa([mt(pl,pl)],[mt(R(-4),mt(pu,mt(pu,pu)))],[mt(lin,lin[0]<0n?ru:rl)],[mt(R(-27),mt(ru,ru))])[0];
 if(pl[0]<=0n||rl[0]<=0n||low[0]<=0n)throw Error('not three positive roots');
}
if(z.join()!=="-16,1815"||defect.join()!=="32,693693")throw Error("constants");
~~~
