# Shift 15: a cover for all nine gaps, with cap bracket 89–109

After the unconditional [shift-12 eight-gap witness](https://github.com/eliottcassidy2000/math/blob/8f704d1b9ea7775343d830e9b7a80762b9d1dcc4/research/gilbreath-shift-twelve-first-certified-eight-gap-packet.md), the next least locally admissible half-gap shift for nine gaps is 15. Its ten endpoint offsets are 0, 30, 64, 108, 154, 184, 250, 280, 310, 340.

A shared CRT progression clears every interior offset using divisors at most **109**. The odd start residue is `20340123654558979846650894076738519887565453` modulo `279734996817854936178276161872067809674997230`. A nonnegative integral weight vector on the 161 unmarked even positions proves that even fractional covers with cap 83 fail: the demand is 5183 and the sum of the prime-wise maximum supplies is 5181. Thus the smallest upper divisor for a shared cover lies in **[89,109]**, not necessarily at either endpoint. Odd offsets clear by parity.

The progression has no ten-prime packet in its first 250 million nonnegative indices. I first excluded indices with a marked prime divisor up to 150,000, then applied the base-two Miller–Rabin rejection test. 29,205 passed the sieve; 5,099, 913, 146, 25, 4 and 0 survived successive endpoint tests. The rejection calculation is exact, but concerns only this one class and search range. An actual nine-gap packet at shift 15 is not claimed here.

A tenth prescribed gap at this shift would add offset 370, completing all residues modulo 7. No start above 7 can extend that far. The CRT upper bound describes the interiors; conditional actual realization would follow from Dickson because the surviving marked tuple is admissible.

```js
const E=[0,30,64,108,154,184,250,280,310,340],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],r=[2,2,6,1,5,16,12,21,4,13,23,32,23,36,41,32,31,46,21,51,40,24,67,10,54,58,31,28];
const N=20340123654558979846650894076738519887565453n,M=279734996817854936178276161872067809674997230n,w=[0,52,0,0,45,27,1,29,53,0,35,55,0,54,0,1,9,5,51,23,0,49,2,2,55,70,0,22,67,0,33,5,54,66,8,1,72,4,49,41,0,55,33,0,62,49,16,42,59,0,54,0,44,82,0,13,80,0,84,79,6,70,1,2,32,82,6,40,100,0,73,92,0,84,3,1,39,9,44,98,6,51,6,0,72,80,0,92,0,70,54,3,30,98,2,0,94,0,86,86,0,60,0,4,59,96,0,20,94,0,20,100,0,62,86,0,5,63,0,46,4,20,25,15,44,84,0,51,70,0,48,49,1,11,2,0,75,0,18,55,0,41,4,0,47,73,2,48,0,24,86,1,16,80,0,2,36,0,20,9,3];
const X=Array.from({length:169},(_,i)=>2*i+2).filter(x=>!E.includes(x));
const ok=x=>{if(!x)throw Error("certificate");};
ok(X.length===161&&M===P.reduce((m,p)=>m*BigInt(p),2n)&&N%2n===1n);
ok(P.every((p,j)=>E.every(y=>y%p!==r[j])&&(N+BigInt(r[j]))%BigInt(p)===0n));
ok(X.every(x=>P.some((p,j)=>x%p===r[j])));
let S=0;
for(const p of P.filter(q=>q<=83)){
 let best=0;
 for(let m=0;m<p;m++)if(E.every(y=>y%p!==m))best=Math.max(best,X.reduce((v,x,i)=>v+(x%p===m?w[i]:0),0));
 S+=best;
}
ok(w.reduce((s,x)=>s+x,0)===5183&&S===5181);
ok(new Set([...E,370].map(x=>x%7)).size===7);

```

Optional finite search replay:
```js
const M=279734996817854936178276161872067809674997230n,S=20340123654558979846650894076738519887565453n,A=[0,30,64,108,154,184,250,280,310,340],B=1000000,Q=150000;
const sieve=new Uint8Array(Q+1);
const pp=[];
function inv(a,b){let x=1,y=0,t=b;while(t){let d=Math.floor(a/t);[a,t]=[t,a-d*t];[x,y]=[y,x-d*y];}return (x%b+b)%b;}
for(let p=2;p<=Q;p++)if(!sieve[p]){if(p*p<=Q)for(let q=p*p;q<=Q;q+=p)sieve[q]=1;
if(p>109){let r=BigInt(p),mi=inv(Number(M%r),p),s=Number(S%r);pp.push([p,[...new Set(A.map(x=>((p-((s+x)%p))*mi)%p))]]);}}
function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r;}
function mr(n,a){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let x=pow(a,d,n);if(x===1n||x===n-1n)return true;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;}
function scan(K0,K1){let cnt=Array(11).fill(0);
for(let k=K0;k<K1;k+=B){const J=new Uint8Array(B);for(const [p,rr] of pp){const z=k%p;for(const r of rr)for(let i=(r-z+p)%p;i<B;i+=p)J[i]=1;}
for(let j=0;j<B;j++)if(!J[j]){cnt[0]++;let n=S+M*BigInt(k+j);let i=0;while(i<10&&mr(n+BigInt(A[i]),2n)){i++;cnt[i]++;}if(i===10&&A.every(a=>[3n,5n,7n,11n,13n,17n,19n,23n].every(b=>mr(n+BigInt(a),b))))return {k:k+j,n:String(n),cnt};}}
return {searched:[K0,K1],cnt};}
const ans=scan(0,250000000);
if(JSON.stringify(ans.cnt)!=="[29205,5099,913,146,25,4,0,0,0,0,0]")throw Error("search replay");
```
