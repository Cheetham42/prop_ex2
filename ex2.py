
import os
import numpy as np
import scipy.optimize as opt
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import axes3d
from matplotlib import cm
import argparse


def name(path):
    """
    :param path: the directory holding the energy files
    :return: the name of the molecule (the first part of the first file)
    """
    files = os.listdir(path)
    mol = files[0].split('.')[0]  # molecule name
    return mol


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
    for file in files: #loop over all files in directory
        tmp = file.removeprefix(f'{mol}.r').removesuffix('.out').split('theta') #removes name, filetype and splits at theta ends up with [r,theta]
        r = tmp[0]
        a = tmp[1]

        with open(path+file, 'rt') as f: # open file and extract energy
            for line in f:
                if 'SCF Done' in line: #finds the line that stores energies
                    e = line.split()[4] #takes the energy from the string

        data.append([float(r), np.radians(float(a)), float(e)]) #appends the data array and converts angles to radians

    return np.array(data) #convert python list to numpy array



def equest(energies):
    #returns the geometry and energy of the minimum energy point
    return energies[np.argmin(energies[..., 2])]


def Eplot(energies):
    """
    takes energies in the form [r,theta,E] and display in 3d
    """
    ax = plt.axes(projection='3d')
    ax.set_xlabel('Bond length / $\\AA$')
    ax.set_ylabel('Bond angle / $\\theta$')
    ax.set_zlabel('Energy / $E_h$')
    ax.plot_trisurf(energies[..., 0], energies[..., 1], energies[..., 2], cmap=cm.viridis)
    plt.show()


def Eplot2(energies1,energies2):
    """
    takes 2 sets of energies in the form [r,theta,E] and displays both in 3d
    """
    ax = plt.axes(projection='3d')
    ax.set_xlabel('Bond length / $\\AA$')
    ax.set_ylabel('Bond angle / $\\theta$')
    ax.set_zlabel('Energy / $E_h$')
    ax = plt.axes(projection='3d')
    ax.plot_trisurf(energies1[..., 0], energies1[..., 1], energies1[..., 2], cmap=cm.viridis)
    ax.plot_trisurf(energies2[..., 0], energies2[..., 1], energies2[..., 2], cmap=cm.plasma)
    plt.show()

# generates reasonable values for kr and ktheta
def fit_func1(energies, kr, k0):
    """
    function for optimising to a harmonic potential around the miniumum
    :param energies: energies matrix [r,theta,E]
    :param kr: harmonic stretching frequency
    :param k0: harmonic
    :return: the harmonic energies around the positions in the inputted energies matrix
    """
    equ = equest(energies)
    r = energies[..., 0]
    rbar = equ[0]
    theta = energies[..., 1]
    thetabar = equ[1]
    E0 = equ[2]

    return E0 + 0.5 * kr * (r - rbar) ** 2 + 0.5 * k0 * (theta - thetabar) ** 2


def minenergies(energies ,size):
    """
    :param energies: full energies matrix [r,theta,E]
    :param size: the fraction of the full matrix (along each length) used to fit to a harmonic potential
    :return: the energies within size
    """
    equ = equest(energies) #equilibrium geometry and energy
    rrange = 0.5 * size *(np.max(energies[..., 0] ) - np.min(energies[..., 0])) #range of r from equilibrium (0.5*size*range(r))
    thetarange = 0.5 * size * (np.max(energies[..., 1] ) - np.min(energies[..., 1]))  #range of theta from equilibrium (0.5*size*range(theta))
    minE = []

    for i in energies:
        if equ[0] - rrange < i[0] < equ[0] + rrange and equ[1] - thetarange < i[1] < equ[1] + thetarange: # if the point is withing rrange and thetarange append if not throw away
            minE.append(i)

    return np.array(minE) #turn into numpy matrix for easier manipulation


def fit(energies, size):
    """
    :param energies: full energies matrix [r,theta,E]
    :param size: the fraction of the full matrix (along each length) used to fit to a harmonic potential
    :return: returns the optimised values of kr and ktheta
    """
    p0 = 1, 1
    f0 = opt.curve_fit(fit_func1, minenergies(energies, size), minenergies(energies, size)[..., 2], p0)

    return f0[0][0], f0[0][1]


def k2v(kr, ktheta, equ):
    """
    :param kr: the bond stretching harmonic spring constant
    :param ktheta: the bond bending harmonic spring constant
    :param equ: the equilibrium geometry and energy of the structure
    :return: returns the stretching and bending frequencies of the molecule in cm-1
    """
    vr = 1 / (2 * np.pi) * np.sqrt((kr * 4.359e-18 * 1e20) / (2 * 1.6605e-27)) * 3.3356e-11
    vtheta = 1 / (2 * np.pi) * np.sqrt((ktheta * 4.359e-18) / (((equ[0] * 1e-10) ** 2) * 0.5 * 1.6605e-27)) * 3.3356e-11

    return vr, vtheta


def fitenergies(energies, size, kr, ktheta):
    """
    :param energies: the full energies matrix [r,theta,E]
    :param size: fraction of the total space sampled to calculate the fitted energies
    :param kr: harmonic stretching constant
    :param ktheta: harmonic bending constant
    :return: returns the Energy in Eh on the same points as the original energies - from the harmonic form for the energy
    """
    equ = equest(energies)
    fitenergies = []
    for i in minenergies(energies, size):
        fitenergies.append([i[0],i[1],equ[2] + 0.5 * kr * (i[0] - equ[0]) ** 2 + 0.5 * ktheta * (i[1] - equ[1]) ** 2])

    return np.array(fitenergies)


# command line argument parsing

parse = argparse.ArgumentParser('please input file directory')
parse.add_argument('directory', help='input directory of energy files here', type=str)
parse.add_argument('--size', type=float, help='the fraction of the energy files used for fitting, takes values from 0-1', default=0.3)
parse.add_argument('-fv', '--fitvis', choices=[0, 1, 2], help= 'if == 0, then visualise output just input values, if == 1 show the fit locally to the minimum, if == 2 show global fit,', type=int ,default=0)

args = parse.parse_args()

path = str(args.directory)
size = args.size
fitvis = args.fitvis

nom = name(path)
Energies = parser(path)
equ = equest(Energies)

print(f'The equiliibrium geometry of {nom} is r={equ[0]} Angstrom , theta={round(np.degrees(equ[1]))} degrees, with energy={round(equ[2],3)} Hartree')\

kr, ktheta = fit(Energies, size)
vr, vtheta = k2v(kr, ktheta, equ)

print(f'The stretching mode of {nom} has frequency vr={round(vr)} cm-1 and the bending mode of {nom} has frequency v={round(vtheta)} cm-1')

if fitvis == 0:
    Eplot(Energies)
elif fitvis == 1:
    fitE = fitenergies(Energies, size, kr, ktheta)
    Eplot2(minenergies(Energies, size), fitE)
elif fitvis == 2:
    fitE = fitenergies(Energies, 1, kr, ktheta)
    Eplot2(Energies, fitE)


