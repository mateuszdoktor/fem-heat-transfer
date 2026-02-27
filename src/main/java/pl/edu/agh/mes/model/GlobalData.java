package pl.edu.agh.mes.model;

/**
 * Container for global simulation parameters: material properties (conductivity, density,
 * specific heat), boundary condition coefficients (convection coefficient α, ambient
 * temperature), time integration settings (Δt, total time, θ-scheme parameter),
 * and mesh dimensions.
 */
public class GlobalData {
    private double simulationTime;
    private double simulationStepTime;
    private double conductivity;
    private double alpha;
    private double ambientTemp;
    private double initialTemp;
    private double density;
    private double specificHeat;
    private int nN;
    private int nE;
    private double theta = 1.0;

    public double getSimulationTime()                         { return simulationTime; }
    public void setSimulationTime(double simulationTime)      { this.simulationTime = simulationTime; }

    public double getSimulationStepTime()                             { return simulationStepTime; }
    public void setSimulationStepTime(double simulationStepTime)      { this.simulationStepTime = simulationStepTime; }

    public double getConductivity()                           { return conductivity; }
    public void setConductivity(double conductivity)          { this.conductivity = conductivity; }

    public double getAlpha()                              { return alpha; }
    public void setAlpha(double alpha)                    { this.alpha = alpha; }

    public double getAmbientTemp()                        { return ambientTemp; }
    public void setAmbientTemp(double ambientTemp)        { this.ambientTemp = ambientTemp; }

    public double getInitialTemp()                        { return initialTemp; }
    public void setInitialTemp(double initialTemp)        { this.initialTemp = initialTemp; }

    public double getDensity()                            { return density; }
    public void setDensity(double density)                { this.density = density; }

    public double getSpecificHeat()                       { return specificHeat; }
    public void setSpecificHeat(double specificHeat)      { this.specificHeat = specificHeat; }

    public int getnN()                                  { return nN; }
    public void setnN(int nN)                           { this.nN = nN; }

    public int getnE()                                  { return nE; }
    public void setnE(int nE)                           { this.nE = nE; }

    public double getTheta()                            { return theta; }
    public void setTheta(double theta)                  { this.theta = theta; }
}
