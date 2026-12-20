inline float fluctuations(float x,float phase,float y,float seed){
 float a=phase+1.53f*x+seed*.326f;
 float c=cosf(a),s=sinf(a);
 auto n=[&](float x,float k,float m,float seed,int oct){
  return fbm({k*x+seed,m*c+26.f+seed,m*s+3.f},oct,.56f);
 };
 float macro=n(x,6,2,17,4);
 float q=x+.023f*macro+.007f*n(x,22,10,53,3)+.12f*y;
 float lane=n(q,21,3.8,46,5);
 float w=q+.0086f*lane+.003f*n(x,68,16,190,3);
 float wisps=n(w,93,8,103,4);
 float grain=n(w,291,23,37,3);
 float knots=n(w,37,18,71,4);
 float arc=1-abs(sinf(w*194+2.25f*wisps+.7f*grain+3*a));
 return .57f*macro+.75f*lane+.69f*wisps+.44f*grain+.39f*knots+
        .52f*(arc-.36f)+.70f*sm(.36f,1.26f,knots+lane*.5f);
}
