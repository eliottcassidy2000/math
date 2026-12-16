# The first bad wheel on a partially repeated Pascal mask

Fix dyadic width b=2k≥8. Consider the two-block seam from the [mixed-mask construction](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md): k copies of (C+K,C), followed by b copies of D=C+5K. Append only the first t gaps of the original alternating block, 0≤t≤b. Take C,K positive even, 3 not dividing C, and C<3K so the original strict first hit is at depth b with value 4K. The appended prefix is outside that cone. This is a *same-letter prefix* question, not the [free third-letter, two-local-hit problem](https://github.com/eliottcassidy2000/math/blob/2d186ae81fd85368559888610e66525f8341be82/research/gilbreath-three-mixed-masks-two-hits-width32.md). The endpoints agree with the [complete-repeat optimizations](https://github.com/eliottcassidy2000/math/blob/5bb668b32ee1506c004315c183be575ba6f6963c/research/gilbreath-afa-forced-primorial-ratio-optimization.md).

## Exact local first-fill law

For every odd prime p dividing D, erase the middle block in the *residue walk*, since every step in it is zero. This truth about the residue projection is not a first-hit statement about the integer tape. Put A=2C+K, n=k+floor(t/2), and e=t mod 2. When p divides A the offsets number at most two and never fill p. Otherwise let r be the least nonnegative residue of (C+K)/A modulo p. After division by A, the even and odd boundary sets are the circular intervals [0,n] and [r,r+n+e-1]. The wheel fills exactly when
```
n >= p-1   OR   p-n-e <= r <= n+1.
```
Indeed in the second case the unfilled part of the even interval is [n+1,p-1]. The wrapped low part of the odd interval, if present, ends at most at n-1. Thus the nonwrapped high part must contain the whole complement, exactly the two displayed inequalities. In particular one *unpaired* appended mark can be decisive. The minimal total alternating length at which this wheel fills is the minimum of 2(p−1), 2 max(r−1,p−r), and 1+2 max(r−1,p−r−1), with a nonnegative pair count. Subtract b to obtain the first appended gap index (nonpositive means the wheel was already full). At width eight and (C,K)=(10,40), p=7 has A=4 and r=2 modulo 7; four pairs do not fill, but the very next mark does.

## Forced factors and the exact width-eight price curve

All primes p≤b+1 divide D; otherwise the middle progression fills the wheel by itself. For each p≤n+1 the even addresses of the collapsed tape force p|A. For p≠3, the linear equations D=C+5K and A=2C+K then force p|K and p|C (their coefficient determinant is −9). Modulo 3 we instead need C=K≠0, which is sufficient there. Parity is included by the even gaps. Thus enumerate D in multiples of the primorial through b+1 and K in multiples of the primorial through n+1 with 3 removed, in the strict interval D/8<K<D/5. For the remaining wheels use actual modular walks through prime 2b+t+1, then CRT gives a common origin; no larger prime can fill by cardinality.

At b=8 the sharp largest gap (the middle D) and the unique minimizing (C,K) are:

| Appended gaps t | Least D | (C,K) |
|---|---:|---|
| 0 | 210 | (10,40) |
| 1–2 | 1470 | (70,280) |
| 3–5 | 1890 | (490,280) |
| 6–7 | 2310 | (560,350) |
| 8 | 2730 | (980,350) |

The cost jumps sevenfold before a whole additional pair has been appended. This is an exact model of a boundary diagnostic that forgets a terminal mark, versus a global test that sees that mark, as in the [earlier distinction between left-edge trace and arithmetic gap tape](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/05-knowledge/results/forest_20260926_gilbreath.md). It gives neither actual consecutive-prime realizations nor a Gilbreath proof.

## Replay

The local-interval formula is checked against direct residue walks for 38,389 parameter classes. The optimization exhausts the forced divisibility candidates up to a verified witness.
```js
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(p=>n%p);
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(prime);
function covered(p,b,t,d,c,k) {
 let x=0,S=new Set([0]);
 for(let i=0;i<2*b+t;i++){
  x=(x+(i>=b&&i<2*b?d:c+(i%2===0?k:0)))%p; S.add(x);
 }
 return S.size===p;
}
let checks=0;
for(const b of [4,8,16,32,64])for(let t=0;t<=b;t++)for(const p of primes(b+1).filter(p=>p>3)){
 const n=(b+t)>>1,e=t%2;
 for(let k=0;k<p;k++){
  const c=(5*p-5*k)%p,a=(2*c+k)%p;
  let r=0;while(r<p && r*a%p!==(c+k)%p)r++;
  const fills=a!==0&&(n>=p-1||p-n-e<=r&&r<=n+1);
  if(fills!==covered(p,b,t,0,c,k))throw Error("local formula");
  checks++;
 }
}
function least(b,t,top) {
 const ps=primes(2*b+t+1);
 const P=ps.filter(p=>p<=b+1).reduce((a,p)=>a*BigInt(p),1n);
 const Q=ps.filter(p=>p<=((b+t)>>1)+1&&p!==3).reduce((a,p)=>a*BigInt(p),1n);
 for(let m=1;m<=top;m++){
  const D=P*BigInt(m),win=[];
  for(let K=(D/(8n*Q)+1n)*Q;5n*K<D;K+=Q){
   const C=D-5n*K;if(C%3n===0n)continue;
   if(ps.some(p=>{const q=BigInt(p);return covered(p,b,t,Number(D%q),Number(C%q),Number(K%q));}))continue;
   win.push([String(C),String(K)]);
  }
  if(win.length)return [m,String(D),win];
 }
 throw Error("cap not reached");
}
const part=Array.from({length:9},(_,t)=>least(8,t,13));
if(String(part.map(a=>a[1]))!=="210,1470,1470,1890,1890,1890,2310,2310,2730")throw Error("partial");
console.log(checks,part);
```
