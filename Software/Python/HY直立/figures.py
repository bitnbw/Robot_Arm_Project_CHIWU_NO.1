from upright import *
from PIL import Image, ImageDraw, ImageFont
from functools import lru_cache
import os
ink='#162f42';mut='#4f6879';teal='#04796f';gold='#db711e';blue='#2564ab';light='#cfe4e6'
@lru_cache(None)
def ft(s,b):
    return ImageFont.truetype(str(Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/('msyhbd.ttc' if b else 'msyh.ttc')),s)
def text(x,y,t,s=22,c=ink,b=False,anchor='lm'):d.text((x,y),str(t),font=ft(s,b),fill=c,anchor=anchor)
def new(title,st):
    global im,d
    im=Image.new('RGB',(1800,1160),'#edf3f6');d=ImageDraw.Draw(im)
    text(55,47,'池物一号    /    HY 06        麦克风直立方案',24,teal,True)
    text(55,110,title,43,ink,True)
    text(55,166,st,24,mut)
def panel(a,b,c,e):
    d.rounded_rectangle((a,b,c,e),20,fill='white')
def ln(x,y,r,v,col=mut,w=2):d.line((x,y,r,v),fill=col,width=w)
def dim(x,y,r,v,t,atr=0):
    ln(x,y,r,v,blue,2)
    for a,c,k in [(x,y,1),(r,v,-1)]:
        u=12*k if y==v else 0;z=12*k if x==r else 0
        d.polygon([(a,c),(a+u+z*.38,c+z+u*.38),(a+u-z*.38,c+z-u*.38)],blue)
    if y==v:text((x+r)/2,y-23,t,21,blue,True,'mm')
    else:text(x+13,(y+v)/2+atr,t,21,blue,True)
def diagram():
    new('J6 水平侧接防震架，机身保持直立','概念接口图    /    尺寸单位 mm    /    机身按 Ø52 × 162，防震架及连接尺寸均待实测。')
    panel(45,210,925,1115);panel(950,210,1755,766);panel(950,790,1755,1115)
    text(85,256,'侧视　·　中心与环面的高度关系',27,ink,True)
    X=210;Y=665;k=2.85;C=X+86*k
    def box(x1,z1,x2,z2,col):
        d.rectangle((X+x1*k,Y-z2*k,X+x2*k,Y-z1*k),col)
    box(-32,-21,-4,21,'#8096a7');box(-4,-12,0,12,ink)
    box(0,-14,6,14,gold);box(6,-10,26,14,gold)
    box(26,-6,146,6,'#3b5364')
    box(60,-40,112,122,ink)
    for z in range(51,120,4):box(61,z,111,z+.8,'#6f8b9e')
    box(60,43,112,46,'#b1bfca');box(55,-30,117,28,'#34566a')
    box(70,-90,102,-40,'#50657a');box(80,-115,92,-90,ink)
    for s in [-1,1]:
        for v in [-1,1]:
            ln(C+31*s*k,Y+v*26*k,C+55*s*k,Y,teal,7)
    for x in range(90,693,21):ln(x,Y,x+11,Y,blue,1)
    ln(C,Y-41*k,C+195,Y-41*k,blue,2)
    d.ellipse((C-7,Y-41*k-7,C+7,Y-41*k+7),fill='white',outline=blue,width=3)
    text(684,Y-41*k,'机身中点 P',22,blue,True)
    dim(638,Y-41*k,638,Y,'41')
    text(687,Y+5,'环面 C',21,teal,True)
    dim(799,Y-122*k,799,Y+40*k,'162',-85)
    dim(627,Y+40*k,627,Y+115*k,'75  插头预留')
    text(99,573,'J6',23,mut,True)
    text(306,746,'仅支承外环',21,gold,True,'rm')
    ln(265,725,257,697,gold)
    text(665,985,'XLR 向下',22,mut)
    ln(651,985,C+21,985,mut)
    for x in [X,C]:ln(x,Y+121*k,x,1066,blue)
    dim(X,1050,C,1050,'盘外平面至环心 86')
    text(990,256,'俯视　·　短叉与外圈耳座',27,ink,True)
    x=1120;y=514;k=3.0;C=x+86*k
    def top(a,b,r,w,col):
        d.rectangle((x+a*k,y+b*k,x+(a+r)*k,y+(b+w)*k),fill=col)
    def circle(rad,col,wd=3):
        d.ellipse((C-k*rad,y-k*rad,C+k*rad,y+k*rad),outline=col,width=wd)
    circle(60,ink,18);circle(30,teal,10);circle(26,ink,4)
    for a in np.arange(8)*np.pi/4:
        for s in [-1,1]:
            ln(C+30*k*np.cos(a+s*.2),y+30*k*np.sin(a+s*.2),C+54*k*np.cos(a),y+54*k*np.sin(a),teal,4)
    top(-23,-20,19,40,'#8196a5');top(-4,-12,4,24,ink)
    top(0,-14,13,28,gold);top(13,7,13,7,gold);top(13,-14,13,7,gold)
    top(13,-6,21,12,ink)
    ln(x,404,x,464,blue);ln(x+78,404,x+78,464,blue)
    dim(x,414,x+78,414,'26')
    dim(1596,y-180,1596,y+180,'Ø120')
    text(1000,612,'侧耳夹持',21,gold,True);ln(1095,600,1163,563,gold)
    ln(C,y,C+124,y,blue,5);d.polygon([(C+126,y),(C+106,y-10),(C+106,y+10)],blue)
    text(C,y-30,'收音正面',19,blue,True,'mm')
    text(987,842,'接口预留',27,ink,True)
    for i,s in enumerate(['输出参考盘 Ø24 × 4，短叉毛坯 26 × 28 × 28。','叉内净宽 14，侧耳假设宽 12。顶部限转面贴合耳座。','保留内筒与弹性绳悬挂，底部线缆另作卸力。','孔距、螺纹与紧固形式待测。STEP 未开孔。']):
        text(993,902+i*52,s,23,mut if i<3 else gold,i==3)
    im.save(DIR/'侧接尺寸.png')
def heat():
    new('保持直立时，哪些位置能转向？','左图按 10 mm 格距和 15° 水平方位步距筛查终点。右图逐段核验原录音区的 ±45° 扫转，位置参考为机身中点。')
    panel(45,208,883,1124);panel(904,208,1754,1124)
    text(82,258,'直立姿态工作空间　/　终点通过方向数',26,ink,True)
    text(945,258,'128 个录音格点　/　连续转向时间（s）',26,ink,True)
    X=lambda x:140+x*.99;Y=lambda y:965-(y-100)*.99
    for z in range(100,701,100):
        ln(X(0),Y(z),X(650),Y(z),light,1);text(X(0)-12,Y(z),z,19,mut,anchor='rm')
    for x in range(0,601,100):
        ln(X(x),Y(100),X(x),Y(730),light,1);text(X(x),Y(100)+24,x,19,mut,anchor='mm')
    cols=['#bee2e3','#77c3bb','#27928b','#095d62']
    for r in h.data(input_path('直立工作空间.csv')):
        a,b,_,t=map(int,r[:4])
        if t:d.rectangle((X(a-5),Y(b+5),X(a+5),Y(b-5)),cols[np.searchsorted([6,12,18],t)])
    d.rectangle((X(255),Y(355),X(335),Y(195)),outline=gold,width=4)
    text(85,318,'Z / mm',18,mut);text(755,989,'R / mm',18,mut)
    for i,t in enumerate(['1–6','7–12','13–18','19–24']):
        xx=95+i*189;d.rectangle((xx,1041,xx+31,1063),cols[i]);text(xx+41,1052,t,20,mut)
    text(85,1092,'白色代表未扫描或无通过解。橙框为右图区域。',20,mut)
    x0=1026;y0=338;dx=81;dy=40
    text(936,318,'Z / mm',18,mut);text(1669,1001,'R / mm',18,mut)
    for i in range(8):text(x0+(i+.5)*dx,1001,260+i*10,19,mut,anchor='mm')
    for j in range(16):text(x0-13,y0+(j+.5)*dy,350-j*10,19,mut,anchor='rm')
    for r in h.data(input_path('直立128点连续复算.csv')):
        a,b=map(int,r[:2]);x=x0+(a-260)//10*dx;y=y0+(350-b)//10*dy
        col='#c4e9e2' if r[4]=='1' else ('#ffe2c9' if r[3]=='1' else '#e5ebf0')
        d.rectangle((x+1,y+1,x+dx-2,y+dy-2),col)
        text(x+.5*dx,y+.5*dy,r[22] if r[3]=='1' else '—',18,ink,True,'mm')
    d.rectangle((x0+dx*4,y0,x0+dx*8,y0+dy*14),outline=teal,width=4)
    text(951,1050,'绿色 88 点通过筛选，橙色 20 点余量不足，灰色 20 点未连通。',20,mut)
    text(951,1090,'框内 56 点均通过。各点之间的任意过渡仍需单独验算。',20,mut)
    im.save(DIR/'直立工作区.png')
if __name__=='__main__':diagram();heat()
