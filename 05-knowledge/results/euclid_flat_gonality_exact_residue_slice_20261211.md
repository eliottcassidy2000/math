# Exact finite gonality within an arithmetic slice of slopes

Take n≥3, an integer threshold T with T²<2n, and unit slopes m modulo n satisfying m≡r mod d, d|n. The count of flat-Hodge slopes of gonality at most T is S−P/4, with the following completely explicit CRT/floor-sum S and P. We use the [Newton-width identification](https://github.com/eliottcassidy2000/math/commit/dc31899c5609b35d95d2b2797041dad5e691fe93) and the [two-line overlap subtraction](https://app.slack.com/archives/C0CR5PHT4LR/p1796998321179159) as inputs.

**Ray contribution S.** For every signed primitive direction (a,b) with a>0, b≠0 and gcd(a,b)=1, and every t|n with t(a+|b|)≤T, put g=n/t. Its least positive lattice multiplier is t exactly when gcd(n,b−ma)=g. Expand that condition as Σ_(q|t) μ(q)·1_(gq | b−ma). For each q, set h=gq, discard gcd(a,h)>1 (then the direction's primitivity makes the linear congruence impossible), and combine m≡a⁻¹b mod h with m≡r mod d by CRT. If compatible, write c mod L for the result, L|n. This term contributes μ(q)φ(n)/φ(L) if gcd(c,L)=1, and zero otherwise. This includes both slope signs without assuming the slice is sign-symmetric.

**Pair contribution P.** Enumerate signed primitive first-coordinate rows (a,c), |a|,|c|≤T, with gcd(a,c)=1. Find u,v with ua+vc=1. Every pair of vectors ((a,b),(c,e)) of positive determinant n has
```
b = a j − n v,  e = c j + n u,  j ∈ Z.
```
Its slope is j mod n, not a separate congruence variable: b≡ja and e≡jc, and ua+vc=1. In fact gcd(b,e)=gcd(j,n), since ub+ve=j and ae−cb=n. The constraints |b|≤T−|a| and |e|≤T−|c| give an integer interval [L,R] for j (a zero coefficient is a fixed inequality). Count j in that interval with j≡r mod d and gcd(j,n)=1 by summing μ(q) times the floor count in the simultaneous congruences j≡0 mod q, j≡r mod d over q|n. Thus the determinant shell costs O(T²·2^ω(n)) interval congruence counts plus the Bézout computations, without enumerating every slope for every row.

**Why this corrects the overlap.** Each slope lattice has at most two unoriented short lines. Two independent vectors of length at most T have determinant n up to sign and are a basis. Any third vector not on either line would be their sum or difference up to sign, from the same determinant bound applied to each pair. In rotated coordinates (x+y,x−y), the three-in-a-square condition forces their determinant ≤T² by the determinant bound for the hexagon |s|,|t|,|s+t|≤T. This contradicts determinant 2n there. Each two-line slope contributes four positively oriented ordered pairs exactly. Inclusion–exclusion stops at S−P/4.

At n=105, T=10, the slice 1 mod 5 has five short slopes, while 2 mod 5 has eight; the slice sizes are equal. At n=120, T=7, the two slices have respectively three and zero. These are finite digit effects, not contradictions to the asymptotic Haar law over wide classes.

The following JS core was checked against direct enumeration in 14,854 cases (n=3…150, d|n and d≤16, every unit class mod d, and all strict radii ≥2). It checks the one- and two-line counts separately.
```js
const abs=Math.abs, mod=(a,m)=>((a%m)+m)%m;
function eg(a,b){if(!b)return [abs(a),Math.sign(a),0];let q=Math.trunc(a/b),[g,x,y]=eg(b,a-q*b);return [g,y,x-q*y]}
const gcd=(a,b)=>eg(a,b)[0];
const inv=(a,m)=>{const [g,x]=eg(a,m);if(g!==1)throw Error("inverse");return mod(x,m)};
function crt(a,m,b,n){let g=gcd(m,n);if((b-a)%g)return null;let h=n/g;let z=h===1?0:mod((b-a)/g*inv(m/g,h),h);return [mod(a+m*z,m*h),m*h];}
function divisors(n){let D=[];for(let j=1;j<=n;j++)if(n%j===0)D.push(j);return D}
function mob(n){let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return n===1?s:-s}
function phi(n){let v=n;for(let p=2;p<=n;p++)if(n%p===0){v-=v/p;while(n%p===0)n/=p;}return v}
function inInterval(a,m,L,R){return R<L?0:Math.floor((R-a)/m)-Math.floor((L-1-a)/m);}
function finite(n,T,d,r){
 const D=divisors(n),Fn=phi(n);
 let S=0,P=0;
 for(let a=1;a<T;a++)for(let b=-T+a;b<=T-a;b++)if(b&&gcd(a,b)===1)
 for(let t of D){if(t*(a+abs(b))>T)break;let g=n/t;
 for(let q of D){if(t%q)continue;let mq=mob(q),h=q*g;if(!mq||gcd(a,h)!==1)continue;
 let z=crt(mod(b*inv(a,h),h),h,r,d);
 if(z&&gcd(z[0],z[1])===1)S+=mq*Fn/phi(z[1]);
 }}
 for(let a=-T;a<=T;a++)for(let c=-T;c<=T;c++){
 let [g,u,v]=eg(a,c);if(g!==1)continue;
 let L=-Infinity,R=Infinity;
 for(let [k,x,M] of [[a,-n*v,T-abs(a)],[c,n*u,T-abs(c)]]){
 if(k===0){if(abs(x)>M){L=1;R=0;break;}}else{
 let z=(-M-x)/k,w=(M-x)/k;L=Math.max(L,Math.ceil(Math.min(z,w)));R=Math.min(R,Math.floor(Math.max(z,w)));
 }}
 if(R<L)continue;
 for(let q of D){let mq=mob(q);if(!mq)continue;let z=crt(0,q,r,d);if(z)P+=mq*inInterval(...z,L,R);}
 }
 return [S-P/4,S,P/4];
}
```
