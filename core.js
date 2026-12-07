'use strict';
/* Fairway Cam shared core: aerodynamics, flight simulation, Kalman tracker. */
(function(root){
const BALL_MM=42.67;
const CLUBS={
  'Driver':{loft:10.9,launch:10.9,spin:2686,speed:167},
  '3 Wood':{loft:15,launch:9.2,spin:3655,speed:158},
  '5 Iron':{loft:27,launch:12.1,spin:5280,speed:132},
  '7 Iron':{loft:34,launch:16.3,spin:7097,speed:120},
  '9 Iron':{loft:42,launch:20.4,spin:8647,speed:102},
  'Pitching Wedge':{loft:46,launch:24.2,spin:9304,speed:94},
  'Sand Wedge':{loft:56,launch:28,spin:10200,speed:83}
};
function estSpin(club,speedMph,launch){
  const c=CLUBS[club];
  return Math.max(1500,c.spin*(speedMph/c.speed)*(1+0.035*(launch-c.launch)));
}

/* ---- aerodynamics: lift from Lyu et al. 2018 quadratic fit (S<=0.25) with linear extension;
        drag: Reynolds sigmoid (drag crisis) plus spin term. Same functional forms as the
        open-source opengolfcoach crate. ---- */
function liftCoeff(S){
  if(S<=0.25)return 1.99*S-3.255*S*S;
  return 0.2941+0.3625*(S-0.25);
}
function dragCoeff(re,S){
  const stat=0.225+(0.5-0.225)/(1+Math.exp(0.0002*(re-80000)));
  return stat+0.18*(1-Math.exp(-3*S*S));
}

/* 3-D flight. x downrange, y up, z right. backspin rpm > 0; sidespin rpm > 0 curves the ball right.
   launch = vertical launch angle (deg); az = start direction (deg, + right). */
function sim3d(o){
  const m=.04593,r=BALL_MM/2000,D=BALL_MM/1000,A=Math.PI*r*r,rho=o.rho||1.19,g=9.81,nu=1.5e-5,dt=.002;
  const L=o.launch*Math.PI/180,az=(o.az||0)*Math.PI/180,v0=o.v;
  let vx=v0*Math.cos(L)*Math.cos(az),vy=v0*Math.sin(L),vz=v0*Math.cos(L)*Math.sin(az);
  let x=0,y=0,z=0,t=0,apex=0,wb=(o.backspin||0)*Math.PI/30,ws=(o.sidespin||0)*Math.PI/30;
  const pts=[[0,0,0]];let n=0;
  while(t<15){
    const sp=Math.sqrt(vx*vx+vy*vy+vz*vz),w=Math.hypot(wb,ws);
    const S=r*w/sp,re=sp*D/nu,cd=dragCoeff(re,S),cl=Math.max(0,liftCoeff(S));
    const q=.5*rho*A*sp;           // force = q*sp*C
    const ux=vx/sp,uy=vy/sp,uz=vz/sp;
    let lx=0,ly=0,lz=0;
    if(w>1e-6){const ax=0,ay=-ws/w,az2=wb/w;       // spin axis
      lx=ay*uz-az2*uy;ly=az2*ux-ax*uz;lz=ax*uy-ay*ux;
      const ln=Math.hypot(lx,ly,lz)||1;lx/=ln;ly/=ln;lz/=ln}
    const ax_=(-cd*ux+cl*lx)*q*sp/m,ay_=(-cd*uy+cl*ly)*q*sp/m-g,az_=(-cd*uz+cl*lz)*q*sp/m;
    const px=x,py=y,pz=z,ovx=vx,ovy=vy,ovz=vz;
    vx+=ax_*dt;vy+=ay_*dt;vz+=az_*dt;
    x+=(ovx+vx)/2*dt;y+=(ovy+vy)/2*dt;z+=(ovz+vz)/2*dt;t+=dt;
    const k=Math.exp(-0.001*sp*dt);wb*=k;ws*=k;
    if(y>apex)apex=y;
    if(++n%25===0)pts.push([x,y,z]);
    if(y<0&&t>0.05){const f=py/(py-y||1);
      const cx=px+(x-px)*f,cz=pz+(z-pz)*f;pts.push([cx,0,cz]);
      return{carry:cx,offline:cz,apex,time:t,land:Math.atan2(-vy,vx)*180/Math.PI,pts3:pts,pts:pts.map(p=>[p[0],p[1]])}}
  }
  return{carry:x,offline:z,apex,time:t,land:0,pts3:pts,pts:pts.map(p=>[p[0],p[1]])};
}
function sim(v,launchDeg,rpm){return sim3d({v,launch:launchDeg,backspin:rpm,sidespin:0,az:0})}
/* rough sidespin guess from the measured curve (deg of start-line drift over the tracked frames) */
function sidespinFromCurve(curveDeg){return Math.max(-3500,Math.min(3500,curveDeg*400))}

/* ---- Kalman tracker: constant velocity, independent x/y axes, pixel units ---- */
class KF1{
  constructor(x,v,pv){this.x=x;this.v=v;this.p00=25;this.p01=0;this.p11=pv}
  predict(dt,q){
    this.x+=this.v*dt;
    const p00=this.p00+dt*(this.p01+this.p01)+dt*dt*this.p11+q*dt*dt*dt*dt/4;
    const p01=this.p01+dt*this.p11+q*dt*dt*dt/2;
    const p11=this.p11+q*dt*dt;
    this.p00=p00;this.p01=p01;this.p11=p11;
  }
  update(z,r){
    const s=this.p00+r,k0=this.p00/s,k1=this.p01/s,y=z-this.x;
    this.x+=k0*y;this.v+=k1*y;
    const p00=(1-k0)*this.p00,p01=(1-k0)*this.p01,p11=this.p11-k1*this.p01;
    this.p00=p00;this.p01=p01;this.p11=p11;
  }
}
class BallKalman{
  constructor(x,y,pv,q,r){this.kx=new KF1(x,0,pv*pv);this.ky=new KF1(y,0,pv*pv);this.q=q;this.r=r}
  predict(dt){this.kx.predict(dt,this.q);this.ky.predict(dt,this.q);return{x:this.kx.x,y:this.ky.x,sx:Math.sqrt(this.kx.p00+this.r),sy:Math.sqrt(this.ky.p00+this.r)}}
  update(x,y){this.kx.update(x,this.r);this.ky.update(y,this.r)}
  get pos(){return{x:this.kx.x,y:this.ky.x}}
}

const api={BALL_MM,CLUBS,estSpin,liftCoeff,dragCoeff,sim3d,sim,sidespinFromCurve,BallKalman};
if(typeof module!=='undefined'&&module.exports)module.exports=api;
else Object.assign(root,{Core:api});
})(typeof window!=='undefined'?window:globalThis);
