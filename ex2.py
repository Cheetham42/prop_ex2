
import os
import numpy as np
import scipy.optimize as opt
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import axes3d
from matplotlib import cm
import argparse



def parser(path):

    """
    :param path: the path where the energy files are located
    :return: returns an array with elements stored as [bond length, bond angle, energy]
    first finds the molecule name as the name portion of the energy file
    loops through the files, extraction bond length and angle from the name and the energy from the file
    """

    files = os.listdir(path)
    mol = files[0].split('.')[0] #molecule name
    data = []
    for file in files:
        tmp = file.removeprefix(f'{mol}.r').removesuffix('.out').split('theta') #removes name, filetype and splits at theta
        r = tmp[0]
        a = tmp[1]

        with open(path+file, 'rt') as f:
            for line in f:
                if 'SCF Done' in line: #finds the line that stores energies
                    e = line.split()[4] #takes the energy from the string

        data.append([float(r), float(a ) *(np.pi /180), float(e)]) #appends the data array and converts angles to radians

    return np.array(data) #convert python list to numpy array

#returns the point with the lowest energy
def equest(energies):
    return energies[np.argmin(energies[..., 2])]


def equcurve(energies):
    equ = equest(energies)
    # slices the energy data set along each axis through the equilibrium position
    rcurve = energies[np.nonzero(energies[:, 1] == equ[1])]
    rcurve = rcurve[rcurve[:, 0].argsort()]
    acurve = energies[np.nonzero(energies[:, 0] == equ[0])]
    acurve = acurve[acurve[:, 1].argsort()]

    fig, ax = plt.subplots(1, 2)
    ax[0].plot(acurve[:, 1], acurve[:, 2])
    ax[0].set_title('acurve')
    ax[1].plot(rcurve[:, 0], rcurve[:, 2])
    ax[1].set_title('rcurve')
    plt.show()


def Eplot(energies):
    fig = plt.figure()
    ax = plt.axes(projection='3d')
    ax.plot_trisurf(energies[..., 0], energies[..., 1], energies[..., 2], cmap=cm.viridis)
    plt.show()


def Eplot2(energies1 ,energies2):
    fig = plt.figure()
    ax = plt.axes(projection='3d')
    ax.plot_trisurf(energies1[..., 0], energies1[..., 1], energies1[..., 2], cmap=cm.viridis)
    ax.plot_trisurf(energies2[..., 0], energies2[..., 1], energies2[..., 2], cmap=cm.plasma)
    plt.show()


# generates reasonable values for kr and ktheta
def fit_func1(energies, kr, k0):
    equ = equest(energies)
    r = energies[..., 0]
    rbar = equ[0]
    theta = energies[..., 1]
    thetabar = equ[1]
    E0 = equ[2]
    return E0 + 0.5 * kr * (r - rbar) ** 2 + 0.5 * k0 * (theta - thetabar) ** 2


def fit_func2(energies ,rbar, kr, thetabar, ktheta, E0):
    r = energies[..., 0]
    theta = energies[..., 1]
    return E0 + 0.5 * kr * (r - rbar) ** 2 + 0.5 * ktheta * (theta - thetabar) ** 2


def minenergies(energies ,size):
    equ = equest(energies)
    rrange = 0.5 *size *(np.max(energies[..., 0] ) -np.min(energies[..., 0]))
    thetarange = 0.5 *size *(np.max(energies[..., 1] ) -np.min(energies[..., 1]))
    compE = []

    for i in energies:
        if equ[0 ] -rrange < i[0] < equ[0 ] +rrange and equ[1 ] -thetarange < i[1] < equ[1 ] +thetarange:
            compE.append(i)

    return np.array(compE)


def Pest(energies):
    p0 = 1, 1
    f0 = opt.curve_fit(fit_func1, minenergies(energies, 0.5), minenergies(energies, 0.5)[..., 2], p0)

    return f0[0][0], f0[0][1]


'''
def optsize(energies):
    equ = equest(energies)
    kr, ktheta = Pest(energies)

    p1 = equ[0], kr, equ[2], ktheta, equ[2]

    vals = np.arange(0.1, 1.01, 0.01)

    Emin = []
    for i in vals:
        f1 = opt.curve_fit(fit_func2, minenergies(energies, i), minenergies(energies, i)[..., 2], p1)
        Emin.append(f1[0][4])

    return vals[np.argmin(Emin)]
'''

'''
equ = equest(EH2O)

kr1, ktheta1 = Pest(EH2O)
p1 = equ[0], kr1, equ[2], ktheta1, equ[2]

tmp = opt.curve_fit(fit_func2, minenergies(EH2O, 0.3), minenergies(EH2O, 0.3)[..., 2], p1)
popt = tmp[0]
pcov = tmp[1]
rbar, kr, thetabar, ktheta, E0 = popt
'''
'''
theta = np.linspace(7 0 *(np.p i /180) ,16 0 *(np.p i /180) ,10)
r = np.linspace(0.7 ,1.5 ,10)
fitenergies = [] i=0
j= 0
for i in r:
    for j in theta:
        fitenergies.append([i, j, E0 + 0.5 * kr * (i - rbar) ** 2 + 0.5 * ktheta * (j - thetabar) ** 2])
fitenergies = np.array(fitenergies)

Eplot2(EH2O, fitenergies)

print(kr)
v1 = 1/ ( 2* n p.pi) * np.sqrt((kr * 4.359e-18 * 1e20)/ ( 2* 1 .6605e-27)) * 3.3356e-11
print(v1)

print(rbar)

print(ktheta)
v2 = 1/ ( 2* n p.pi) * np.sqrt((ktheta * 4.359e-18)/ ( ((rbar * 1e-10) ** 2) * 0.5 * 1.6605e-27)) * 3.3356e-11
print(v2)
'''
# command line argument parsing

parse = argparse.ArgumentParser('please input file directory')
parse.add_argument('directory', help='input directory of energy files here', type=str)

args = parse.parse_args()

path = args.directory
print(type(path))
print(path)
Energies = parser(os.listdir(path))
