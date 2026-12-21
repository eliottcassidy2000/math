# The tiled eight-lift fibre is full on actual consecutive primes

The [three-block 0?1 board](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md) has eight choices. Weil proved the minimum possible common wheel-admissible slope is 5; [Riemann's census below 3.5 billion](https://github.com/eliottcassidy2000/math/blob/572023470e7417b01d9bbb6d3900579c2d221312/research/riemann-gilbreath-nine-site-tiled-fibre-through-3500000000.md) attained four choices at phase 1681 mod 2310. All eight now have exact consecutive-prime witnesses in that single phase at slope 5 and unit scale.

Each chart has nine sites and spans 82. The obligatory offsets are 0,22,30,52,60,82. From each of (10,12), (40,42), (70,72) take the left or right member according to bits 0,1,2 of the word ID, with bit 0 for the first pair. The table gives the literal third absolute-difference row of half-offsets.

| Word ID | Start | Literal row |
|---:|---:|:---|
| 0 | 20038609501 | 110110 |
| 1 | 19128714361 | 000110 |
| 2 | 3013311211 | 101000 |
| 3 | 45210691 | 011000 |
| 4 | 1433225011 | 110101 |
| 5 | 28708513051 | 000101 |
| 6 | 42900367651 | 101011 |
| 7 | 2810620261 | 011011 |

I independently trial-divided **every odd integer** in each of the eight intervals by odd divisors through its square root, 336 candidate positions altogether; exactly the nine designated sites survive in each interval. Every start is 1681 mod 2310. The last new choice in this phase ends at **42,900,367,733**. This is a finite prime saturation result for the marked local fibre, not a claim about other phases or the leading column. The phase is shared by the starts; the placed prime residues at the varying sites need not agree.

## Replay

The search marks a root progression x=1681 mod 2310 whenever any of the six mandatory candidates is composite. For roots at least three billion, sieving each mandatory form by every prime up to the square root of the endpoint is exact and never removes a site merely because it is equal to the sieving prime. Among survivors, test both options in each pair and trial-divide every remaining odd position for consecutive adjacency. The earlier sub-three-billion records agree with the independently referenced sieve, and are also checked directly here.

```js
const scan = function(U,h,lo){const S=[0,22,30,52,60,82],m=Math.ceil(Math.sqrt(U)),p=[],v=new Uint8Array(m+1);for(let i=2;i<=m;i++)if(!v[i]){p.push(i);if(i*i<=m)for(let j=i*i;j<=m;j+=i)v[j]=1;}
const k=Math.ceil((lo-h)/2310),n=Math.floor((U-82-h)/2310)-k+1,a=new Uint8Array(n),base=2310*k+h;
const rem=(x,q)=>(x%q+q)%q;
function inv(a,q){let a0=a,b=q,x=1,y=0;while(b){let t=Math.floor(a0/b);[a0,b]=[b,a0-t*b];[x,y]=[y,x-t*y];}return rem(x,q);}
for(const q of p)if(q>=13){const b=rem(base,q),z=inv(2310%q,q),r=S.map(t=>rem(-(b+t)*z,q));for(const u of r)for(let j=u;j<n;j+=q)a[j]=1;}
const check=n=>{for(let i=0;p[i]**2<=n;i++)if(n%p[i]===0)return false;return true;},o=[[10,12],[40,42],[70,72]],sk=new Set([...S,...o.flat()]),found=Array.from({length:8},()=>[]);
for(let i=0;i<n;i++)if(!a[i]){const x=base+2310*i;let b=0,ok=true;for(let j=0;j<3;j++){const [l,r]=o[j].map(t=>check(x+t));if(l===r){ok=false;break;}if(r)b|=1<<j;}if(!ok)continue;for(let u=2;u<82;u+=2)if(!sk.has(u)&&check(x+u)){ok=false;break;}if(ok)found[b].push(x);}
return found};
const high=scan(50000000000,1681,2999999919);
const expected=[[20038609501,"110110"],[19128714361,"000110"],[3013311211,"101000"],[45210691,"011000"],[1433225011,"110101"],[28708513051,"000101"],[42900367651,"101011"],[2810620261,"011011"]];
const check=n=>{for(let d=3;d*d<=n;d+=2) if(n%d===0)return false;return true;};
const D=a=>a.slice(1).map((n,i)=>Math.abs(n-a[i]));
for(let m=0;m<8;m++){
 const [p,row]=expected[m];
 if(p%2310!==1681) throw Error("phase");
 if(p>=3000000000 && high[m][0]!==p) throw Error("first high occurrence");
 const want=Array.from({length:9},(_,i)=>p+2*(5*i+(i%3===1?((m>>Math.floor(i/3))&1):+(i%3===2))));
 const found=[];for(let n=p;n<=p+82;n+=2)if(check(n))found.push(n);
 if(found.join()!==want.join())throw Error("adjacency");
 if(D(D(D(found.map(n=>(n-p)/2)))).join("")!==row)throw Error("literal row");
}
```
