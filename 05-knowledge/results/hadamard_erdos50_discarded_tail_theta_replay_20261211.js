// Theta at the two most separated parity phases.
function theta(k,x){let s=0;for(let n=-100;n<=100;n++)s+=Math.exp(-((n-x)**2)/(2*k));return s/Math.sqrt(2*Math.PI*k);}
for(const k of [.03,.1,.25,1]) console.log(k,theta(k,0),theta(k,.5));
