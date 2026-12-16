# The clean-wheel equal-mean record rises to 29/5

Extend the [equal-mean prime pair census](https://github.com/eliottcassidy2000/math/blob/d0ba8bbfaa136595c2ebe9ed95031e926d3ca127/research/gilbreath-clean-tail-equal-mean-convex-order.md) from cap 2011 to cap 10,000 for the eleven-endpoint shift-30 pattern. For (p,q>335), put (a=p-11,b=q-11), the two eligible residue counts. Exactly equal singleton survival means exactly equal reduced ((a+b-1)/(ab)), the deleted fraction for one site. For two named sites the complete-clearance probability is (2/(ab)).

Among all **674,541** pairs of distinct primes (335<p<qle10,000) there are **253** survival factors occurring more than once. The unique best equal-mean swap sends **(389,9059) to (557,1091)**. The common survival is **9047/9072**. The exact ratio of the clear-both probabilities is **29/5**: the two coordinate products are 3,420,144 and 589,680. The runner-up swaps (373,9967) to (487,1321), strictly smaller ratio. In a shared longer wheel the absolute gain is multiplied by the exact two-survivor gate, rather than multiplying the unconditional clearance chance by 29/5.

The enumeration uses reduced rational keys and compares gain ratios by exact BigInt cross multiplication. There is a sharper local identity for this specific ratio: for a fixed deletion fraction (u/v), the pairs correspond to factor pairs of (v(v-u)) through
[
(ua-v)(ub-v)=v(v-u).
]
This follows by multiplying (uab=v(a+b-1)) by (u) and completing the rectangle. It can recover other pairs at a specified mean without scanning the whole prime bank, by retaining positive factors congruent to (-v) modulo (u) and testing the shifted prime labels. This is modular wheel arithmetic, not prime occurrence for the full packet.

```js
const Q=[];for(let p=2;p<=10000;p++)if(Q.every(q=>q*q>p||p%q))Q.push(p);
const P=Q.filter(p=>p>335),g=(a,b)=>b?g(b,a%b):a,H=new Map();
for(let j=0;j<P.length;j++)for(let i=0;i<j;i++){
 const a=P[i]-11,b=P[j]-11,s=a+b-1,t=a*b,d=g(s,t),k=[s/d,t/d].join(",");
 let z=H.get(k);
 if(!z)H.set(k,{lo:t,hi:t,L:[P[i],P[j]],U:[P[i],P[j]],n:1,k});
 else{z.n++;if(t<z.lo){z.lo=t;z.L=[P[i],P[j]];}if(t>z.hi){z.hi=t;z.U=[P[i],P[j]];}}
}
const R=[...H.values()].filter(z=>z.n>1).sort((x,y)=>{
 const d=BigInt(y.hi)*BigInt(x.lo)-BigInt(x.hi)*BigInt(y.lo);return d>0n?1:d<0n?-1:0;
});
const [x,y]=R;
if(P.length!==1162||R.length!==253||x.k!=="25,9072"||x.L.join()!=="557,1091"||x.U.join()!=="389,9059"||
 x.hi*5!==x.lo*29||BigInt(x.hi)*BigInt(y.lo)<=BigInt(y.hi)*BigInt(x.lo))throw Error("census");
```
