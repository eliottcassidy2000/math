# Prime swaps one unit of slack above the balanced cap

The [certified clean-swap cap record](https://github.com/eliottcassidy2000/math/blob/5d97a9d762ea031ee74442b18a26c48ef48146a7/research/gilbreath-clean-prime-swap-certified-next-cap-record.md) uses the even $K=2$ branch. This branch has an exact integer slack cost and a local obstruction: **slack congruent to 2 mod 3 never occurs** for eleven marks with clean primes above 335.

Use ordered eligible counts $a<c\le d<b$ (prime labels are obtained by adding 11). With $K=2$, $u=c-a$ and $v=d-a$ are positive even integers with $uv=a(a-1)-2$. The even-sum bound gives $u+v\ge2a$. Set $s=(u+v)/2-a$ and $t=(v-u)/2$. The exact equations are
$$
t^2=(2s+1)a+s^2+2,\qquad c=2a+s-t,\qquad d=2a+s+t.
$$
Conversely they give a same-mean swap with gain $a(a-1)/2$ provided the counts are even and ordered as required. Its largest eligible count is
$$
b=\frac{(a-1)(4a^2+(2s-1)a-2)}2=G(a)+a(a-1)s,
\quad G(a)=\frac{(a-1)(4a^2-a-2)}2.
$$
Thus slack is an exact additive cap cost at fixed head and gain.

For the mod-3 exclusion, each eligible count is 0 or 2 mod 3. If $a=0$, the equation $a(c+d-1)-cd=2$ forces $c=d=2$, hence $b=(a-1)cd/2=1$ mod 3, forbidden. For $a=2$, $c,d$ cannot both be zero. If one is zero then $s=(c+d-4a)/2=0$ mod 3; if neither is zero then $s=1$ mod 3.

## Slack one, exactly

At $s=1$ the equation is $t^2=3(a+1)$, so $t=3x$ and $a=3x^2-1$, with $x$ positive odd. The first all-prime instance with all primes above 335 is at $x=16241$:
$$
(791310253,\ 990992473072243581073271779)
\quad\longrightarrow\quad (1582571773,\ 1582669219).
$$
The complete two-site clearance gain is **313,085,949,151,394,161**. The replay rejects each smaller eligible $x$ by compositeness tests (no probable-prime pass is treated as a proof), then certifies all four witness primes by recursive Lucas tests with complete factorizations of their predecessors. This is a first witness in the slack-one family, not a global cap record or an infinitude claim.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
function pow(a,b,n){let r=1n;while(b){if(b&1n)r=r*a%n;a=a*a%n;b>>=1n;}return r;}
function pr(n){for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n])if(n%p===0n)return n===p; if(n<2n)return false;
let d=n-1n,s=0;while(!(d&1n)){s++;d>>=1n;}for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n]){if(a>=n)continue;let y=pow(a,d,n);if(y===1n||y===n-1n)continue;let ok=false;for(let i=1;i<s;i++){y=y*y%n;if(y===n-1n){ok=true;break}}if(!ok)return false;}return true;}
const cert={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"29":["2",["2","2","7"]],"43":["3",["2","3","7"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"67":["2",["2","3","11"]],"113":["3",["2","2","2","2","7"]],"173":["2",["2","2","43"]],"199":["3",["2","3","3","11"]],"331":["3",["2","3","5","11"]],"797":["2",["2","2","199"]],"1039":["3",["2","3","173"]],"1301":["2",["2","2","5","5","13"]],"1429":["6",["2","2","3","7","17"]],"1583":["5",["2","7","113"]],"1709":["3",["2","2","7","61"]],"3167":["5",["2","1583"]],"4021":["2",["2","2","3","5","67"]],"26021":["2",["2","2","5","1301"]],"30763":["2",["2","3","3","1709"]],"80713":["5",["2","2","2","3","3","19","59"]],"88463":["5",["2","11","4021"]],"176927":["5",["2","88463"]],"3230341":["2",["2","2","3","5","17","3167"]],"7494049":["11",["2","2","2","2","2","3","3","26021"]],"179857177":["10",["2","2","2","3","7494049"]],"719428709":["2",["2","2","179857177"]],"791310253":["7",["2","2","3","19","43","80713"]],"1582571773":["2",["2","2","3","3","1429","30763"]],"1582669219":["2",["2","3","13","59","331","1039"]],"96017803073977":["10",["2","2","2","3","7","176927","3230341"]],"990992473072243581073271779":["3",["2","3","3","797","719428709","96017803073977"]]};
const seen=new Set([2n]);
function check(n){
 if(seen.has(n))return;
 const row=cert[String(n)];if(!row)throw Error("missing certificate");
 const [w,F]=[BigInt(row[0]),row[1].map(BigInt)];
 F.forEach(check);
 if(F.reduce((s,p)=>s*p,1n)!==n-1n||pow(w,n-1n,n)!==1n)throw Error("Fermat");
 for(const p of new Set(F))if(gcd((pow(w,(n-1n)/p,n)+n-1n)%n,n)!==1n)throw Error("Lucas");
 seen.add(n);
}
function quartet(x){
 const a=3n*x*x-1n,c=2n*a+1n-3n*x,d=2n*a+1n+3n*x,b=(a-1n)*c*d/2n;
 return [a+11n,c+11n,d+11n,b+11n];
}
const X=16241n;
for(let x=11n;x<X;x+=2n)if(quartet(x).every(pr))throw Error("earlier candidate");
const p=quartet(X);p.forEach(check);
if(p.map(String).join()!=="791310253,1582571773,1582669219,990992473072243581073271779")throw Error("witness");
const [a,c,d,b]=p.map(q=>q-11n);
if((a-1n)*(b-1n)*c*d!==(c-1n)*(d-1n)*a*b||a*b!==313085949151394161n*c*d)throw Error("ratio");
```
