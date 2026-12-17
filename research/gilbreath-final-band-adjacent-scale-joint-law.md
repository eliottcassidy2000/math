# Joint scan law across nested final Gilbreath bands

The [one-width rolling scan](https://github.com/eliottcassidy2000/math/blob/ff982860ee99d0a9dceb99a7c0df2adb9f8fb559/research/gilbreath-final-dyadic-band-fair-rolling-scan.md) is blind to whether the same endpoint is extreme at a second width. Fix N and adjacent dyadic widths R and 2R≤N. Put z^R_i equal to the XOR of the N/R raw gap bits with spacing R and newest index i. The exact edit distance D_R(n) for [N−R,N) is the count of z^R_(n−r) for 1≤r<R. The filters satisfy the literal identity

    z^R_i = z^(2R)_i XOR z^(2R)_(i−R).

No probabilistic hypothesis is needed for this identity. It partitions the wider window's marks into R−1 disjoint pairs and the one unpaired mark at r=R. Under fair raw bits the wider marks are independently fair. A pair contributes (0,0), (0,2), (1,1), or (1,1) to (D_R,D_(2R)), with equal probabilities. Consequently the exact bivariate generating polynomial is

    ((1 + y² + 2xy)/4)^(R−1) (1+y)/2.

In particular the two counts have covariance zero, but they are dependent for R≥2: given D_R=d, the wider count is d + 2 Bin(R−1−d,1/2) + Bernoulli(1/2), with independent terms. Its conditional mean is unchanged but its conditional variance is R−1−d+1/4.

The same XOR relation determines the entire joint chronological collection of narrower scans from the widest series (on windows where all underlying bits are available). At a specified endpoint the multiscale generating polynomial can be computed by a binary tree with independent fair leaf bits and internal XORs. Mark one chain, residue zero, and omit its nodes from the counts while still transporting their parities. At a counted node with level variable t, combine its children by (E_1E_2+O_1O_2, t(E_1O_2+O_1E_2)); replace t by 1 on the omitted chain. E and O are the polynomials conditional in the sense of joint masses with the node's parity even or odd, respectively. A counted leaf uses (1/2,t/2). Sum both root coordinates. This retains the address forgotten by marginal binomial counts.

## Prime endpoints through 1,000,000 (N=2048)

| Adjacent widths | Separate minima | Within 10 edits of both minima, actual | Fair expected count at those cutoffs |
|---|---|---:|---:|
| 128,256 | 41,97 | 14 | 14.46 |
| 256,512 | 97,222 | 0 | 13.98 |
| 512,1024 | 222,455 | 25 | 4.92 |

At the unique 97-flip endpoint for width 256, width 512 instead needs 263; at the unique 222-flip endpoint for width 512, width 256 needs 128. No adjacent pair in the table attains both minima together. The fair expected counts are marginal expectations across the tested endpoint count, not significance levels or an actual-prime model; thresholds were chosen after seeing the prime minima.

```js
function joint(g,N,R){
const K=N/R,z=new Uint8Array(g.length),w=new Uint8Array(g.length);
for(let i=(K-2)*R;i<g.length;i++)for(let b=0;b<K;b+=2)w[i]^=g[i-b*R];
for(let i=(K-1)*R;i<g.length;i++)z[i]=w[i]^w[i-R];
let a=0,b=0,rows=[],mins=[Infinity,Infinity];
for(let r=1;r<R;r++)a+=z[N-1-r];
for(let r=1;r<2*R;r++)b+=w[N-1-r];
for(let n=N-1;n<g.length;n++){
if(n>N-1){a+=z[n-1]-z[n-R];b+=w[n-1]-w[n-2*R];}
rows.push([a,b,n]);mins[0]=Math.min(mins[0],a);mins[1]=Math.min(mins[1],b);
}
let atSmall=rows.filter(([a,b])=>a===mins[0]).map(r=>r[1]),atLarge=rows.filter(([a,b])=>b===mins[1]).map(r=>r[0]);
return {mins,atSmall,atLarge,joint:[0,5,10,15,20].map(d=>rows.filter(([a,b])=>a<=mins[0]+d&&b<=mins[1]+d).length)};
}
function fair(R,a,b){
function bin(n){let z=[2**-n];for(let k=0;k<n;k++)z.push(z[k]*(n-k)/(k+1));return z;}
let M=R-1,p=bin(M),y=0;
for(let d=0;d<=Math.min(a,M);d++){const f=bin(M-d);for(let k=0;k<f.length;k++)y+=p[d]*f[k]*((+(d+2*k<=b) + +(d+2*k+1<=b))/2);}
return 76449*y;
}
let C=new Uint8Array(1000001),g=[];
for(let p=2,last=0;p<=1e6;p++){
 if(C[p])continue;
 if(p*p<=1e6)for(let j=p*p;j<=1e6;j+=p)C[j]=1;
 if(p>2){if(last)g.push(((p-last)/2)&1);last=p;}
}
for(const R of [128,256,512]){
 const a=joint(g,2048,R);
 console.log(R,a,fair(R,a.mins[0]+10,a.mins[1]+10));
}
```
