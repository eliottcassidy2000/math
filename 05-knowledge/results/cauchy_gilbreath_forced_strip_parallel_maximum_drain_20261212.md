# A binary tail drains the maximum across a Gilbreath strip in parallel

Consider a forced absolute-difference strip of F mutable columns with initial integer entries in [0,M], M≥1. At time t the rightmost column reads an external binary bit u(t). If the drive has at most R consecutive zeros, the whole strip enters {0,1} in at most
```
(M−1)(F+R)
```
updates. This sharpens the width dependence in [Ramanujan's periodic-wheel absorption theorem](./ramanujan_gilbreath_periodic_wheel_tail_absorption_20261212.md) from quadratic to linear. It does not certify the early left edge, a particular bound on R for prime input, or Gilbreath's conjecture.

## Realize the driven strip as one ordinary triangle

Restart the strip at any time t₀. A proposed binary drive u(t₀+s) can be reproduced exactly as the left edge of an ordinary binary tail b. Indeed the time-s value at that edge is the XOR of the b_i over all i whose set bits are contained in those of s. The coefficient of b_s is one, so choose b_s recursively. For finite time horizons only the corresponding finite portion is needed. This is an invertible unit triangular binary matrix; no claim about recovering a prime tail is made.

Now the F columns followed by b are an ordinary absolute-difference array. If the first driving one is at time t₀+s, at least one of b₀,…,b_s is 1. After s+F updates, the backward cone of **every** mutable column contains all these tail sites. For any integer maximum m≥2 bounding the current strip, its restarted tail also lies in [0,m]. The [maximum-cone gate](./cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md) rules out the value m above a window containing a 1. Thus the entire strip has decreased to [0,m−1] by t₀+s+F. No column has to wait for its neighbor to become binary first.

Under u with no run of R+1 zeros, restart at each successive time that certifies a smaller maximum and use s≤R. This gives the bound. It also works for arbitrary infinitely many ones: start with τ_M=0, and choose recursively τ_(m−1)=F+min{t≥τ_m:u(t)=1}. This explicit bound applies to a nonperiodic drive. Once binary, the strip stays binary. For width one, equality is possible for the stated formula by placing each 1 after R zeros and starting at M, so the factor in M and R cannot be dropped in general.

## Replay and dictionary

The literal replay below checks 12,400 bounded forced strips with periodic binary drives having one 1 per R+1 times, including every phase. These checks are not needed for the proof for arbitrary binary drives.
```js
let cases=0;
for(let F=1;F<=4;F++)for(let M=2;M<=4;M++)for(let R=0;R<=3;R++){
 const cap=(M-1)*(F+R);
 for(let z=0;z<(M+1)**F;z++){
  let n=z,a=[];
  for(let j=0;j<F;j++){a.push(n%(M+1));n=Math.floor(n/(M+1));}
  for(let phase=0;phase<=R;phase++){
   let w=a.slice();
   for(let t=0;t<cap;t++)w=w.map((x,i)=>Math.abs(x-(w[i+1]??+(t%(R+1)===phase))));
   if(w.some(v=>v>1))throw Error("bound");
   cases++;
  }
 }
}
if(cases!==12400)throw Error("tally");
```
The boundary-to-tail inverse is the [July Pascal/Kummer matrix](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968), whose off-diagonal bits have the [March marked tournament codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c). The eligibility of a triangle for maximum propagation is separately the zero-kernel of a multiplication row, as in the [December modular mask archive](https://github.com/eliottcassidy2000/math/commit/faa6575c4ccba4ea6098b1818025a0bb426db707). Erdős's prime-specific support result encourages seeking bounds on the distance to a 1; it addresses a different right-diagonal read and is not treated as an assumption on this temporal drive.
