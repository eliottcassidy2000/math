// Optional numerical quadrature. Run with Node.js.
function scaledIntegral(D,j,E,N){const t=Math.sqrt((j+E)/D),R=2*E/(D*t),z=R/N;let q=0;for(let a=0;a<N;a++){let x=t-(a+.5)*z;for(let b=0;b<N;b++){let c=t-(b+.5)*z,S=j-D*x*c;const lo=Math.max(-(t-x),(S-x*(t-c))/c),hi=Math.min(t-x,(S+x*(t-c))/c);if(hi>lo)q+=(hi-lo)/x;}}return 2*q*z*z/E**3;}
const out=[];for(const [D,j] of [[2,1],[3,1],[3,2],[8,3],[10,1]])for(const E of [.02,.002,.0002]){const actual=scaledIntegral(D,j,E,430),pred=4*D*D/(3*j*j*(D*D-1)**2);out.push({D,j,E,actual,pred,rel:actual/pred-1});}
console.log(out);
