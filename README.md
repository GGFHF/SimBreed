SimBreed
Javier Ortiz de Artiñano y Álvaro Soto.

Cómo usar SimBreed desde la línea de comandos. 
SimBreed tiene dos modos: "automático" y "manual", y cada uno requiere distintos inputs.
El genotipo de un individuo consiste en loci neutrales (NL), QT loci (QTL) y loci de autoincompatibilidad (SI).
En el modo automático, se genera una población inicial a partir de ciertas frecuencias alélicas especificadas, 
mientras que en el modo manual se da como input directamente una población inicial de individuos ya definidos.
Además, ambos tienen también algunos inputs en común.

TODOS LOS INPUTS DEBEN SER ESPECIFICADOS EN EL ORDEN QUE SE INDICA A CONTINUACIÓN
Recomiendo encarecidamente tomar los inputs del ejemplo como plantilla, prestando atención a sus encabezados cuando tengan.

MODO AUTOMÁTICO
simbreed.py a|A|automatic initialPopulationSize finalPopulationSize groupInitialFrequenciesFile neutralAlleleFrequenciesFile SIAlleleFrequenciesFile QTLAlleleFrequenciesFile QTValuesFile QTVGroupComponentFile Wg Wl [outputFile]

EJEMPLO
python3 simbreed.py a 50 300 groupFrequencies.csv alleleFrequencies.csv selfincompatibility.csv QTLFrequencies.csv QTValues.csv QTVGroupComponent.csv 0.1 0.9 automaticOutput.csv

initialPopulationSize: número que indica el tamaño de la población inicial que se va a generar.
finalPopulationSize: número que indica el tamaño de la población final que se desea simular.
groupInitialFrequenciesFile: archivo en el que se indican las proporciones de cada grupo. Los grupos no tienen nombre. Se pueden especificar tantos grupos como se desee, siempre y cuando sus proporciones sumen 1.
							La población inicial generada NO puede tener individuos híbridos. Todos pertenecen exclusivamente a un único grupo. Su descendencia sí podrá hibridarse.
neutralAlleleFrequenciesFile: archivo .csv separado por ";" en el que se indican los loci neutrales, sus alelos y sus frecuencias alélicas para cada grupo. Puede haber tantos loci y tantos alelos para cada loci como se desee.
SIAlleleFrequenciesFile: archivo .csv separado por ";" en el que se indican los loci de autoincompatibilidad, sus alelos y sus frecuencias alélicas. Se aplican indistintamente del grupo.
QTLAlleleFrequenciesFile: archivo .csv separado por ";" en el que se indican los QTL, sus alelos y sus frecuencias alélicas para cada grupo. Puede haber tantos loci y tantos alelos para cada loci como se desee.
QTValuesFile: archivo .csv separado por ";" en el que se especifica el valor aditivo de cada alelo de QTL sobre cada QTV. Un mismo alelo puede influir sobre varios QTV, y se pueden especificar tantos QTV como se desee. No debe tener encabezado.
QTVGroupComponentFile: archivo .csv separado por ";" en el que se da una matriz V que determina el valor del componente de grupo (vector G) de cada QTV, tal que:
V1 * G = QTVg1
V2 * G = QTVg2
etc
Wg: número que indica la influencia del grupo de cada individuo sobre sus QTV.
Wl: número que indica la influencia de los QTL de cada individuo sobre sus QTV.
outputFile: nombre que se le quiere dar al archivo de salida. Es opcional, por defecto será "output.csv".


MODO MANUAL
python3 simbreed.py m|M|manual initialPopulationFile finalPopulationSize QTValuesFile QTVGroupComponentFile Wg Wl [outputFile]

EJEMPLO
python3 simbreed.py m populationInput.csv 300 QTValues.csv QTVGroupComponent.csv 0.1 0.8 manualOutput.csv

populationInput: archivo .csv separado por ";" que especifica una población de individuos. Puede ser directamente un output de SimBreed. Debe mantenerse su encabezado.
finalPopulationSize: número que indica el tamaño de la población final que se desea simular.
QTValuesFile: archivo .csv separado por ";" en el que se especifica el valor aditivo de cada alelo de QTL sobre cada QTV. Un mismo alelo puede influir sobre varios QTV, y se pueden especificar tantos QTV como se desee.
QTVGroupComponentFile: archivo .csv separado por ";" en el que se da una matriz V que determina el valor del componente de grupo (vector G) de cada QTV, tal que:
V1 * G = QTVg1
V2 * G = QTVg2
etc
Wg: número que indica la influencia del grupo de cada individuo sobre sus QTV.
Wl: número que indica la influencia de los QTL de cada individuo sobre sus QTV.
outputFile: nombre que se le quiere dar al archivo de salida. Es opcional, por defecto será "output.csv".
