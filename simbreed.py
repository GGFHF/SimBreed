#!/usr/bin/python3
# coding: utf-8

# SimBreed by Javier Ortiz de Artiñano Martínez-Larraz and Álvaro Soto de Viana 2023
# GitHub: https://github.com/GGFHF/SimBreed


# PACKAGES
import sys
import numpy as np
import pandas as pd
from statistics import mean
from sklearn.preprocessing import normalize
import json

# DEFINITION OF INDIVIDUAL CLASS ----------------------------------------------------------------------------------------------------------

class Individual:
	def __init__(self, idIndex, group = None, reproductiveValue = None, neutralLoci = None, SILoci = None, QTL = None, father = None, 
				 mother = None, fatherSI = None,
				 harvest = 0,
				 groupInitialFrequencies = None,
				 neutralAlleleFrequencies = None,
				 SIAlleleFrequencies = None,
				 QTLAlleleFrequencies = None,
				 QTValues = None, Wg = 0.5, Wl = 0.5, QTVGroupComponent = np.array([0.1, 0.2, 0.3, 0.4]),
				 externallyDefined = False):
		
		self.idIndex = idIndex
		self.father = father
		self.mother = mother
		self.harvest = harvest
		self.fatherSI = fatherSI
		
		if externallyDefined:
			self.group = group
			self.reproductiveValue = reproductiveValue
			self.neutralLoci = neutralLoci
			self.SILoci = SILoci
			self.QTL = QTL
		else:
			self.group = self.getGroup(groupInitialFrequencies)
			self.getReproductiveValue()
			self.neutralLoci = self.getNeutralLoci(neutralAlleleFrequencies)
			self.SILoci = self.getSILoci(SIAlleleFrequencies)
			self.QTL = self.getQTLoci(QTLAlleleFrequencies)
		
		self.QTV = self.getQTValues(QTValues, QTVGroupComponent, Wg, Wl)
	
	def getGroup(self, groupInitialFrequencies):
		if (self.father == None or self.mother == None):
			initialGroup = np.array([0,0,0,0])
			groupThreshold = np.random.random()
			cumulativeProbability = 0
			for groupId, frequency in enumerate(groupInitialFrequencies.iloc[:,0]):
				cumulativeProbability += frequency
				if groupThreshold <= cumulativeProbability:
					initialGroup[groupId] = 1
					return initialGroup
		else:
			mixedGroup = (self.mother.group + self.father.group)/2
			return mixedGroup
				
	def getReproductiveValue(self):
		if (self.father != None and self.mother != None):
			self.reproductiveValue = (self.father.reproductiveValue + self.mother.reproductiveValue)/2
		else:
			self.reproductiveValue = np.random.random()
	def setReproductiveValue(self, newReproductiveValue):
		self.reproductiveValue = newReproductiveValue
		
	def checkCompatibility(self, pollenDonnor):
		fatherSILocus = pollenDonnor.gameteGenerator(onlySI = True)
		if fatherSILocus in self.SILoci[0] + self.SILoci[1]: #SI loci are not compatible
			return False
		else: #self-incompatibility loci are compatible -> they can reproduce
			self.partnerSILocus = fatherSILocus
			return True
	
	def sexo(self, pollenDonnor, newIndex, QTValues, Wg, Wl, QTVGroupComponent):
		seed = Individual(newIndex, father = pollenDonnor, mother = self, fatherSI = self.partnerSILocus, harvest = self.harvest + 1, QTValues = QTValues, Wg = Wg, Wl = Wl, QTVGroupComponent =QTVGroupComponent)
		return seed
	
	def gameteGenerator(self, onlySI = False):
		#We consider that there are no linked loci. Loci are inherited as if all of them were independent
		# Neutral loci
		gameteNeutral = []
		numberOfLoci = len(self.neutralLoci[0])
		choices = np.random.randint(0,2,numberOfLoci)
		for index, choice in enumerate(choices):
			gameteNeutral.append(self.neutralLoci[choice][index])
		
		# SI Loci
		gameteSI = []
		numberOfLoci = len(self.SILoci[0])
		choices = np.random.randint(0,2,numberOfLoci)
		for index, choice in enumerate(choices):
			gameteSI.append(self.SILoci[choice][index])
			
		# QTL
		gameteQTL = []
		numberOfLoci = len(self.QTL[0])
		choices = np.random.randint(0,2,numberOfLoci)
		for index, choice in enumerate(choices):
			gameteQTL.append(self.QTL[choice][index])
		
		if onlySI:
			return gameteSI
		return gameteNeutral, gameteSI, gameteQTL
	
	def lociInitialPopulation(self, alleleFrequencies, SI = False):
		allelesHaploid = []
		listOfLoci = alleleFrequencies.iloc[:,0].unique()
		groupProportionsIndex = list(self.group).index(1) + 2
		if SI:
			groupProportionsIndex = 2
		initialFrequencies = alleleFrequencies.iloc[:,[0,1,groupProportionsIndex]]
		for loci in listOfLoci:
			alleleNamesAndProbs = initialFrequencies[initialFrequencies.iloc[:,0] == loci].iloc[:,[1,2]]
			numberOfAlleles = alleleNamesAndProbs.shape[0]
			choiceThreshold = np.random.random()
			cumulativeProbability = 0
			for i in range(numberOfAlleles):
				cumulativeProbability += alleleNamesAndProbs.iloc[i,1]
				if cumulativeProbability < choiceThreshold:
					continue
				else:
					chosenAllele = alleleNamesAndProbs.iloc[i,0]
					break
			allelesHaploid.append(chosenAllele)
		return allelesHaploid
	def getNeutralLoci(self, neutralAlleleFrequencies):
		if (self.father == None and self.mother == None):
			neutralAllelesDiploid = []
			for i in 0,1:
				neutralAllelesHaploid = self.lociInitialPopulation(neutralAlleleFrequencies)
				neutralAllelesDiploid.append(neutralAllelesHaploid)
		else:
			motherGamete, _, _ = self.mother.gameteGenerator()
			fatherGamete, _, _ = self.father.gameteGenerator()
			neutralAllelesDiploid = [motherGamete, fatherGamete]
		return neutralAllelesDiploid
	def getSILoci(self, SIAlleleFrequencies):
		if (self.father == None and self.mother == None):
			SIAllelesDiploid = []
			for i in 0,1:
				SIAllelesHaploid = self.lociInitialPopulation(SIAlleleFrequencies, SI = True)
				SIAllelesDiploid.append(SIAllelesHaploid)
		else:
			_, motherGamete, _ = self.mother.gameteGenerator()
			#_, fatherGamete, _ = self.father.gameteGenerator()
			fatherGamete = self.fatherSI
			SIAllelesDiploid = [motherGamete, fatherGamete]
		return SIAllelesDiploid
	def getQTLoci(self, QTLAlleleFrequencies):
		if (self.father == None and self.mother == None):
			QTLAllelesDiploid = []
			for i in 0,1:
				QTLAllelesHaploid = self.lociInitialPopulation(QTLAlleleFrequencies)
				QTLAllelesDiploid.append(QTLAllelesHaploid)
		else:
			_, _, motherGamete = self.mother.gameteGenerator()
			_, _, fatherGamete = self.father.gameteGenerator()
			QTLAllelesDiploid = [motherGamete, fatherGamete]
		return QTLAllelesDiploid
	
	def getQTValues(self, QTValues, QTVGroupComponent, Wg, Wl):
		QTVg = np.dot(QTVGroupComponent, self.group)
		allQTs = dict.fromkeys(QTValues["QT"].unique(),0)
		for allele in self.QTL[0] + self.QTL[1]:
			QTsPerAllele = QTValues.loc[(QTValues["Name"].astype(str) == allele)]["QT"]
			for QTName in QTsPerAllele:
				alleleContribution = QTValues.loc[(QTValues["Name"].astype(str) == str(allele)) & (QTValues["QT"].astype(str) == str(QTName))]["Value"].values.astype(float)
				allQTs[QTName] += alleleContribution
		for i, QTName in enumerate(allQTs.keys()):
			try: 
				allQTs[QTName] = Wg * QTVg[i] + Wl * allQTs[QTName]
			except:
				allQTs[QTName] = Wg * QTVg + Wl * allQTs[QTName]
		return allQTs 
	def declare(self):
		print("I am individual number {}, of group {}, my reproductive value is {}".format(self.idIndex,str(self.group),self.reproductiveValue))

#---------- FUNCTIONS -----------------------------------------------------------------------------------------------

def help(funnyMode = False):
	if funnyMode:
		print("Ey ey ey pequeña")
		print("No tengas miedo")
		print("Eres perfecta")
		return
	print("""\tSimBreed v1.0
SimBreed simulates the production of individuals from an initial population. Each individual´s genotype
is simulated, and is composed by neutral loci, self-incompatibility (SI) loci and quantitative trait loci (QTL).
Each quantitative trait value (QTV) is calculated in every individual.

SimBreed works in two different modes: "automatic" and "manual". 
The automatic mode generates its own
initial population from a set of files which define the group and allelic composition of the desired
initial population. It also requires a file specifying the additive value of each QTL allele and 
the weights of the group component. The weights of the group component and QTL component over the QTVs must also be specified.
Use:
python3 simbreed.py a|A|automatic initialPopulationSize finalPopulationSize groupInitialFrequenciesFile neutralAlleleFrequenciesFile SIAlleleFrequenciesFile QTLAlleleFrequenciesFile QTValuesFile QTVGroupComponentFile Wg Wl [outputFile]
	
The manual mode takes a predefined initial population. It also requires a file specifying the additive value of each QTL allele and 
the weights of the group component. The weights of the group component and QTL component over the QTVs must also be specified.
Use:
python3 simbreed.py m|M|manual initialPopulationFile finalPopulationSize QTValuesFile QTVGroupComponentFile Wg Wl [outputFile]

The documentation includes more information about the required format of each file.
""")
	return


def initialPopulationGenerator(groupInitialFrequenciesFile,
								neutralAlleleFrequenciesFile,
								SIAlleleFrequenciesFile,
								QTLAlleleFrequenciesFile,
								QTValues,
								Wg,
								Wl,
								QTVGroupComponent,
								initialPopulationSize):
	
	groupInitialFrequencies = pd.read_csv(groupInitialFrequenciesFile, delimiter = ";", header = None)
	neutralAlleleFrequencies = pd.read_csv(neutralAlleleFrequenciesFile, delimiter= ";")
	SIAlleleFrequencies = pd.read_csv(SIAlleleFrequenciesFile, delimiter= ";")
	QTLAlleleFrequencies = pd.read_csv(QTLAlleleFrequenciesFile, delimiter= ";")
	
	population = []
	
	for i in range(initialPopulationSize):
		population.append(Individual(i, groupInitialFrequencies = groupInitialFrequencies,
										neutralAlleleFrequencies = neutralAlleleFrequencies,
										SIAlleleFrequencies = SIAlleleFrequencies,
										QTLAlleleFrequencies = QTLAlleleFrequencies,
										QTValues = QTValues,
										QTVGroupComponent = QTVGroupComponent,
										Wg = Wg,
										Wl = Wl))
	return population

def initialPopulationLoader(initialPopulationFile,
							QTValues,
							Wg,
							Wl,
							QTVGroupComponent):
	
	populationInput = pd.read_csv(initialPopulationFile, delimiter = ";").set_index("Id")
	population = []
	populationInput.filter(regex="SI")
	for i in populationInput.index:
		group = np.asarray(json.loads(populationInput.loc[i, "Group"]))
		reproductiveValue = float(populationInput.loc[i, "ReproductiveValue"])
		harvest = int(populationInput.loc[i, "Harvest"])
		
		SILociRaw = list(populationInput.filter(regex="SI").loc[i, :])
		SIHalploidSet1 = []
		SIHalploidSet2 = []
		for j in range(len(SILociRaw)):
			if j % 2 == 0:
				SIHalploidSet1.append(SILociRaw[j])
			else:
				SIHalploidSet2.append(SILociRaw[j])
		SILoci = [SIHalploidSet1, SIHalploidSet2]
		
		neutralLociRaw = list(populationInput.filter(regex="NL").loc[i, :])
		NLHalploidSet1 = []
		NLHalploidSet2 = []
		for j in range(len(neutralLociRaw)):
			if j % 2 == 0:
				NLHalploidSet1.append(neutralLociRaw[j])
			else:
				NLHalploidSet2.append(neutralLociRaw[j])
		neutralLoci = [NLHalploidSet1, NLHalploidSet2]
		
		QTLRaw = list(populationInput.filter(regex="QTL").loc[i, :])
		QTLHalploidSet1 = []
		QTLHalploidSet2 = []
		for j in range(len(QTLRaw)):
			if j % 2 == 0:
				QTLHalploidSet1.append(QTLRaw[j])
			else:
				QTLHalploidSet2.append(QTLRaw[j])
		QTL = [QTLHalploidSet1, QTLHalploidSet2]
		tree = Individual(i, group = group,
						  reproductiveValue = reproductiveValue,
						  harvest = harvest,
						  SILoci = SILoci,
						  neutralLoci = neutralLoci,
						  QTL = QTL,
						  externallyDefined=True,
						  QTValues = QTValues,
						  Wg = Wg,
						  Wl = Wl,
						  QTVGroupComponent = QTVGroupComponent
						 )
		population.append(tree)
	return population

def breeder(population, maxPopulationSize, QTValues, Wg, Wl, QTVGroupComponent):
	
	indexList = []
	for tree in population:
		indexList.append(tree.idIndex)
	firstIndex = min(indexList)
	lastInitialIndex = max(indexList)
	initialPopulationSize = len(population)
	# Generating offspring
	
	newIndex = lastInitialIndex + 1
	while len(population) < maxPopulationSize:
		mother = population[np.random.randint(0,initialPopulationSize)]
		father = population[np.random.randint(0,initialPopulationSize)]
		reproductionValue = mean([mother.reproductiveValue, father.reproductiveValue])
		reproductionThreshold = np.random.random()
		if reproductionValue < reproductionThreshold:
			continue
		elif mother.checkCompatibility(father):
			newIndex = len(population)
			population.append(mother.sexo(father, newIndex, QTValues = QTValues, Wg = Wg, Wl = Wl, QTVGroupComponent = QTVGroupComponent))

	# Standardizing reproductive values
	allReproductiveValues = []
	for tree in population:
		allReproductiveValues.append(tree.reproductiveValue)
	newReproductiveValues = normalize([allReproductiveValues], norm = "max")
	for index, tree in enumerate(population):
		tree.setReproductiveValue(newReproductiveValues[0][index])
	
	return population

def outputManager(population, outputFile):
	# Output
	## Manage loci column names. Since the species is diploid, for each loci there are two alleles (Loci.1 and Loci.2)
	dummyTree = population[-1]
	numberOfQTV = len(dummyTree.QTV.keys())
	numberOfNeutralLoci = len(dummyTree.neutralLoci[0])
	numberOfQTL = len(dummyTree.QTL[0])

	QTVNamesList = []
	for QTVName in dummyTree.QTV.keys():
		QTVNamesList.append(QTVName)

	QTLNamesList = []
	for i in range(numberOfQTL):
		QTLNamesList.append(f"QTL{i+1}.1")
		QTLNamesList.append(f"QTL{i+1}.2")
		
	neutralLociNamesList = []
	for i in range(numberOfNeutralLoci):
		neutralLociNamesList.append(f"NL{i+1}.1") #NL stands for "neutral loci"
		neutralLociNamesList.append(f"NL{i+1}.2")

	## Define output columns
		
	outputDf = pd.DataFrame(columns = ["Id", "Group", "MotherId", "FatherId", "ReproductiveValue", "Harvest", "SI.1", "SI.2"] + QTVNamesList + QTLNamesList + neutralLociNamesList).set_index("Id")

	## Generate the output dataframe
	indexList = []
	
	for tree in population:
		indexList.append(tree.idIndex)
		try:
			motherId = tree.mother.idIndex
			fatherId = tree.father.idIndex
		except:
			motherId = "None"
			fatherId = "None"
		
		SIList = []
		for SILoci in tree.SILoci:
			SIList.append(SILoci[0])
		
		QTVList = []
		for QTVName in tree.QTV.keys():
			QTVList.append(round(float(tree.QTV[QTVName]),5))
		
		QTLList = []
		for loci in range(numberOfQTL):
			QTLList.append(tree.QTL[0][loci])
			QTLList.append(tree.QTL[1][loci])
		
		neutralLociList = []
		for loci in range(numberOfNeutralLoci):
			neutralLociList.append(tree.neutralLoci[0][loci])
			neutralLociList.append(tree.neutralLoci[1][loci])
		groupAsString = str(list(tree.group))
		newRow = [groupAsString, motherId, fatherId, tree.reproductiveValue, tree.harvest] + SIList + QTVList + QTLList + neutralLociList
		outputDf.loc[len(outputDf)] = newRow
	outputDf.index = pd.RangeIndex(start = min(indexList), stop = min(indexList) + len(outputDf), name = "Id")
	outputDf.to_csv(outputFile, sep = ";")
	return
	

if __name__ == '__main__':
	
	if len(sys.argv) == 1:
		print("¡Not enough arguments! There are {}".format(len(sys.argv)))
		help()
		exit()
	
	# Mode selection:
	mode = sys.argv[1]
	
	if mode in "M" or mode in "m" or mode == "manual":
		automaticMode = False
	elif mode in "A" or mode in "a" or mode == "automatic":
		automaticMode = True
	elif mode == "mequieres?":
		help(funnyMode=True)
		exit()
	else:
		help()
		exit()
	
	# Initial population definition
	if automaticMode:
		if len(sys.argv) < 10:
			print("¡Not enough arguments!")
			help()
			exit()
		initialPopulationSize, maxPopulationSize, groupInitialFrequenciesFile, neutralAlleleFrequenciesFile, SIAlleleFrequenciesFile, QTLAlleleFrequenciesFile, QTValuesFile, QTVGroupComponentFile, Wg, Wl = sys.argv[2:12]
		Wg = float(Wg)
		Wl = float(Wl)
		initialPopulationSize = int(initialPopulationSize)
		maxPopulationSize = int(maxPopulationSize)
		
		QTValues = pd.read_csv(QTValuesFile, delimiter= ";", names = ["Name", "Value", "QT"])
		QTVGroupComponent = np.loadtxt(QTVGroupComponentFile, delimiter = ";")
		try:
			outputFile = sys.argv[12]
		except:
			outputFile = "output.csv"
		
		initialPopulation = initialPopulationGenerator(groupInitialFrequenciesFile,
								neutralAlleleFrequenciesFile,
								SIAlleleFrequenciesFile,
								QTLAlleleFrequenciesFile,
								QTValues,
								Wg,
								Wl,
								QTVGroupComponent,
								initialPopulationSize)
	else:
		if len(sys.argv) < 7:
			print("¡Not enough arguments!")
			help()
			exit()
		initialPopulationFile, maxPopulationSize, QTValuesFile, QTVGroupComponentFile, Wg, Wl = sys.argv[2:8]
		Wg = float(Wg)
		Wl = float(Wl)
		maxPopulationSize = int(maxPopulationSize)
		
		QTValues = pd.read_csv(QTValuesFile, delimiter= ";", names = ["Name", "Value", "QT"])
		QTVGroupComponent = np.loadtxt(QTVGroupComponentFile, delimiter = ";")
		try:
			outputFile = sys.argv[8]
		except:
			outputFile = "output.csv"
		
		initialPopulation = initialPopulationLoader(initialPopulationFile,
							QTValues,
							Wg,
							Wl,
							QTVGroupComponent)
	finalPopulation = breeder(initialPopulation, maxPopulationSize, QTValues = QTValues, Wg = Wg, Wl = Wl, QTVGroupComponent = QTVGroupComponent)
	outputManager(finalPopulation, outputFile)
	print(f"Done! Results can be found in {outputFile}")


