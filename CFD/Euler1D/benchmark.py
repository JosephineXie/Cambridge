import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from euler import CASES, solve, exact

def plot(i,case,x,runs):
    z = np.linspace(0,1,3001)
    ref = exact(case,z)
    fig,axes = plt.subplots(1,3,figsize=(13,4.3))
    fig.subplots_adjust(left=.065,right=.98,bottom=.19,top=.71,wspace=.29)
    fig.text(.062,.89,f'0{i}   /   {case[0]}',fontsize=19,weight='bold',color='#142e46')
    fig.text(.063,.802,f'1D Euler     •     t = {case[3]}     •     400 cells     •     CFL 0.45',color='#42576b')
    for k,ax in enumerate(axes):
        ax.plot(z,ref[:,k],color='#16283d',lw=2,label='Exact')
        for name,color in zip(runs,['#cf5525','#007d85']):
            ax.plot(x,runs[name][:,k],color=color,lw=1.4,label=name,
                    marker='o' if name=='SLIC' else None,ms=2.8,markevery=10)
        ax.set(xlim=(0,1),xlabel='Position x',ylabel=['Density','Velocity','Pressure'][k])
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.18)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper right',
               bbox_to_anchor=(.982,.94),ncol=3,frameon=False)
    fig.savefig(f'results/case{i}.png',dpi=150)
    plt.close(fig)

def main():
    Path('results').mkdir(exist_ok=True)
    with open('results/errors.csv','w',newline='') as fp:
        table = csv.writer(fp)
        table.writerow('case,cells,cfl,method,steps,fallbacks,L1_density,L1_velocity,L1_pressure,mass_balance,momentum_balance,energy_balance'.split(','))
        for i,case in enumerate(CASES,1):
            for n,cfl in [(400,.8),(100,.45),(200,.45),(400,.45)]:
                runs = {}
                for m in ['FORCE','SLIC']:
                    x,w,b,s,f = solve(case,n,m,cfl)
                    err = abs(w-exact(case,x)).mean(axis=0)
                    table.writerow([case[0],n,cfl,m,s,f,*err,*b])
                    runs[m] = w
            plot(i,case,x,runs)

if __name__=='__main__':
    main()
