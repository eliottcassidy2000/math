# The two-vertex strong probe does not need its low bits

In the [four-party six-vertex gate bank](https://github.com/eliottcassidy2000/math/blob/0f2bed658ff50ad90297fb5081b760a11abdaae6/research/hardy-chan-pak-four-party-full-count-two-vertex-probe.md), each gate contributes one of the six pairs
\[
 (h_i,f_i)=(27,288),(37,352),(29,320),(33,336),(37,376),(33,360).
\]
The \(6m+2\)-vertex strong collar reports \(H=\prod h_i+\prod f_i\). Retain the bit length of \(H\) and the first \(b\) binary digits, counting the leading 1. **For all sufficiently large \(m\), \(b=O(\log m)\) recovers the entire six-type histogram**, not just the intersection. Conversely this particular readout needs at least \(4\log_2m-O(1)\) leading digits in the worst case. The oracle model supplies the length and the requested leading digits; this does not lower the cost of computing the Hamilton count.

First, \(F=\prod f_i\) distinguishes the histograms already. If \(x_1,\dots,x_6\) are the multiplicities, \(v_{11},v_7,v_{47}\) of \(F\) give \(x_2,x_4,x_5\), respectively. Set \(s=m-x_2-x_4-x_5\). Then \(x_1=s-v_5(F)\), \(x_6=(v_3(F)-x_4)/2-x_1\), and \(x_3=v_5(F)-x_6\). These are valuations at fixed small primes only.

For distinct histograms, [Matveev's homogeneous logarithm bound](https://www.mathnet.ru/eng/im314) gives \(|\log F_1-\log F_2|\ge c m^{-K}\), with absolute effective \(c,K>0\), by using the fixed six primes supporting \(F\) and integer exponents of size \(O(m)\). For each histogram,
\[
 0\le\log H-\log F\le(37/288)^m.
\]
The resulting logarithms of \(H\) therefore remain separated by at least \((c/2)m^{-K}\) eventually. A fixed leading-digit bin at a fixed bit length has logarithmic diameter at most \(2^{1-b}\). Choose \(b\) so that this is smaller than the separation. Decode by matching the bin against the finite histogram inventory. No claim is made about efficiency in the binary encoding of \(m\).

For the lower bound the possible bit lengths run from that of \(288^m+27^m\) through that of \(376^m+37^m\); call the number of these length slots \(E_m=O(m)\). The number of distinct outputs of the length-and-prefix oracle is at most \(E_m2^{b-1}\) for \(b\ge1\), while there are \(\binom{m+5}{5}\) histograms. This yields \(b\ge1+\lceil\log_2(\binom{m+5}{5}/E_m)\rceil\), giving the claimed order. This lower bound is for the full histogram, not merely the intersection.

Exact census: \(m=1,\ldots,26\) have finite optimal leading widths
\[
 6,9,10,13,13,14,15,17,17,18,17,21,21,21,21,21,21,21,21,22,22,24,25,25,25,25.
\]
At \(m=26\) this checks 169,911 histograms: the largest exact answer is 223 bits, but length and 25 leading digits suffice and 24 fail. The observed nonmonotonicity at 10–11 is genuine. The finite and eventual ranges need not touch.

## Exact replay

    const P=[[27,288],[37,352],[29,320],[33,336],[37,376],[33,360]];
    for(let m=1;m<=26;m++){
      const L=[], V=P.map(([h,f])=>Array.from({length:m+1},(_,k)=>
        [BigInt(h)**BigInt(k),BigInt(f)**BigInt(k)]));
      function go(i,n,h,f){
        if(i===5){L.push(h*V[i][n][0]+f*V[i][n][1]);return;}
        for(let k=0;k<=n;k++)go(i+1,n-k,h*V[i][k][0],f*V[i][k][1]);
      }
      go(0,m,1n,1n); L.sort((a,b)=>a<b?-1:a>b?1:0);
      let prev=0n,ell=0,b=1;
      for(const x of L){
        const l=x.toString(2).length;
        if(x===prev)throw Error("collision");
        if(ell===l)b=Math.max(b,l-(x^prev).toString(2).length+1);
        prev=x;ell=l;
      }
      console.log(m,L.length,b,ell);
    }

The sorted-adjacency test is exact because equal-length numbers with a common prefix form an interval. This is a precision bound, separate from the number of physical probes, public communication, and realization of prescribed Hamilton-path counts.
