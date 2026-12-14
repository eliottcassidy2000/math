# The first 262,144 prime-wall bits need 14,568 address states

The [infinite nonautomaticity theorem](./gilbreath_red_boundary_prime_colours_not_automatic_20261214.md) rules out a fixed finite machine for the complete black/white wall. The finite problem lets a machine know the horizon and use different transitions at each of its eighteen binary input digits. It still requires **14,568 states at its widest layer** to produce the first 262,144 actual wall parity bits exactly. Moreover, if a machine has only 64 states at the cut leaving nine digits, it makes at least **66,752 mistakes (25.46%)**, even if every other layer is unrestricted. The second number is a lower bound, not an optimum approximation claim.

## Exact width on the genuine, shifted wall

List odd primes from \(p_0=3\), put \(s_i=((p_i-1)/2)\bmod2\), and let \(P\) be the binary Pascal transform. The normalized half-gap parity is the adjacent XOR of \(s\). Hence the wall bits are \(z_t=(Ps)_{t+1}\), not \((Ps)_t\). The first \(2^{18}\) wall values use odd primes through 3,681,151; the final needed Pascal coefficient is \(s_0+s_{2^{18}}\) mod two. On the remaining indices the Boolean-lattice Pascal transform is the ordinary in-place XOR butterfly.

After a most-significant-first prefix, the remaining output table is the aligned block indexed by that prefix. Equal tables can share a state and distinct ones cannot; choosing the appropriate half on each transition constructs an exact machine meeting these lower bounds simultaneously. At the cut leaving four bits unread, there are 14,568 distinct sixteen-bit tables. At smaller cuts of suffix width at most three there are at most 256 tables, and at larger cuts there are at most 8,192 prefixes. Thus the exact maximum is 14,568. The input is the address alone; there is no claim that Rule 90 cannot evolve this wall given the prime tape.

## Approximation with a 64-state bottleneck

At the cut leaving nine digits, let \(x_1,\ldots,x_{512}\) be the 512 aligned wall blocks of length \(L=512\). Their closest pair has distance 201 (uniquely, blocks 321 and 337 with zero-based indices). To improve the uniform-minimum bound, use the **entire near-neighbor profile** and charge each block separately before merging them.

For each \(i\), let \(S_i(m)\) be the sum of its \(m-1\) shortest distances to other blocks. For \(m\ge1\) let \(T(m)\) be the sum of the \(m\) smallest values of \(S_i(m)\) over the whole board. Any cluster \(C\) of size \(m\) must have twice its internal pair-distance sum at least \(T(m)\): the incident distances drawn within the cluster can never be cheaper than the nearest \(m-1\) distances per block. If all blocks in that cluster use a common predicted table with total error \(E\), then, writing \(a_j\) for the number of errors in coordinate \(j\),
\[
 \frac{T(m)}2\le\sum_{j=1}^L a_j(m-a_j)\le mE-E^2/L.
\]
The first sum is exactly the pair-distance sum; the last inequality is Cauchy. Minimize over integer \(0\le E\le mL/2\) for a cluster lower bound \(F(m)\), with \(F(0)=0\). We may use a majority table for the lower bound since it is the best unconstrained table for that cluster. For an arbitrary larger error the lower bound remains valid. An integer recurrence then relaxes the partition problem:
\[
 \operatorname{LB}(c,v)=\min_{0\le m\le v}\{\operatorname{LB}(c-1,v-m)+F(m)\},\qquad
 \operatorname{LB}(0,0)=0 .
\]
It allows different clusters to reuse their cheapest hypothetical neighbors, so it cannot overstate the true cost. The exact recurrence gives \(\operatorname{LB}(64,512)=66{,}752\), attained in this relaxation by taking all cluster sizes eight, where \(F(8)=1043\). This is stronger than simply charging distance 201 to every pair (which gives 57,744 by Jensen). The code verifies the recurrence with integer comparisons, not rounded roots.

The atlas's comparison-lattice card suggests keeping the actual residual table rather than a pooled statistic; the phase-splice card distinguishes the legal shared report from an unconstrained per-site correction; and the sorted-cut card motivates charging elementary incidences before replacing them by a global minimum. The result rules out a small address-only explanation of the two colors. It does not distinguish integer heights 1 and 3, or eliminate the growing-entry height-three phase on the route from height six to two. The available asymptotic height-five exclusion still has no explicit cutoff matching its finite scan.

~~~js
function wall(M=262144){
 const sieve=new Uint8Array(4000001), p=[];for(let i=2;i*i<sieve.length;i++)if(!sieve[i])for(let k=i*i;k<sieve.length;k+=i)sieve[k]=1;
 for(let i=3;i<sieve.length&&p.length<=M;i+=2)if(!sieve[i])p.push(i);if(p.length!==M+1)throw Error("short sieve");
 const s=p.map(x=>x>>1&1), a=Uint8Array.from(s.slice(0,M));
 for(let d=1;d<M;d*=2)for(let i=0;i<M;i++)if(i&d)a[i]^=a[i^d];
 const W=new Uint8Array(M); W.set(a.slice(1));W[M-1]=s[0]^s[M];
 const width=[];for(let k=0;2**k<=M;k++){const l=2**k; if(l===16){const seen=new Set();for(let i=0;i<M;i+=l){let code=0;for(let j=0;j<l;j++)code=2*code+W[i+j];seen.add(code);}width.push(seen.size);}else if(l<=8){const seen=new Set();for(let i=0;i<M;i+=l)seen.add(W.slice(i,i+l).join(""));width.push(seen.size);}else{const seen=new Set();for(let i=0;i<M;i+=l)seen.add(W.slice(i,i+l).join(""));width.push(seen.size);}}
 const n=512,L=512, packed=Array.from({length:n},(_,r)=>{const a=new Uint32Array(16);for(let i=0;i<L;i++)a[i>>5]|=W[r*L+i]<<(i&31);return a;});
 const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
 let min=999,pair=[];const D=Array.from({length:n},()=>new Uint16Array(n));for(let i=0;i<n;i++)for(let j=0;j<i;j++){let d=0;for(let k=0;k<16;k++)d+=pc(packed[i][k]^packed[j][k]);D[i][j]=D[j][i]=d;if(d<min){min=d;pair=[[j,i]];}else if(d===min)pair.push([j,i]);}
 const S=D.map(row=>{let k=0;return Uint32Array.from(Array.from(row).sort((a,b)=>a-b),v=>k+=v);});
 const low=[0];for(let m=1;m<=n;m++){let sums=S.map(row=>row[m-1]).sort((a,b)=>a-b), two=0;for(let i=0;i<m;i++)two+=sums[i];
 let l=0,h=m*L/2;while(l<h){let c=Math.floor((l+h)/2);if(2*(m*c*L-c*c)>=two*L)h=c;else l=c+1;}low[m]=l;}
 const INF=1e9, layers=[new Int32Array(n+1).fill(INF)];layers[0][0]=0;
 for(let c=1;c<=64;c++){const dp=new Int32Array(n+1).fill(INF),prev=layers[c-1];for(let j=0;j<=n;j++)for(let m=0;m<=j;m++)dp[j]=Math.min(dp[j],prev[j-m]+low[m]);layers.push(dp);}
 let vol=n, sizes=[];for(let c=64;c>=1;c--){for(let m=0;m<=vol;m++)if(layers[c][vol]===layers[c-1][vol-m]+low[m]){sizes.push(m);vol-=m;break;}}
 return {prime:p.at(-1),width,min,pair,improved:layers[64][n],sizes,low:low.slice(0,17)};
}
const r=wall();
if(r.prime!==3681151||Math.max(...r.width)!==14568||r.min!==201||r.improved!==66752)throw Error(JSON.stringify(r));
console.log(r);
~~~
