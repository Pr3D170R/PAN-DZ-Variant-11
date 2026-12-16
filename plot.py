import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
fig.suptitle('Ту-154   /   Вариант 11     •     Учебная модель с приближёнными характеристиками', fontsize=15)
for key, label, style, color in [('time','Минимум времени','-','#006782'),('fuel','Минимум топлива','--','#c64b18')]:
    with (root / (key+'.csv')).open() as f:
        rows = list(csv.DictReader(f))
    def col(k):
        return [float(r[k] or 'nan') for r in rows]
    distance = [v/1000 for v in col('L_m')]
    for ax,x,y,xl,yl in zip(axes.flat,[col('V_kmh'),col('t_s'),distance,distance],
        ['H_m','alpha_deg','H_m','G_kg'],['Скорость, км/ч','Время, с','Дальность, км','Дальность, км'],
        ['Высота, м','Угол атаки, °','Высота, м','Израсходовано топлива, кг']):
        ax.plot(x,col(y),style,color=color,label=label,lw=2,drawstyle='steps-pre' if y=='alpha_deg' else 'default')
        ax.set(xlabel=xl,ylabel=yl)
        ax.grid(alpha=.22)
        ax.legend(frameon=False)
for ext in ('png','pdf'):
    fig.savefig(root/('graphs.'+ext),dpi=170)
