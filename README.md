# Bias-corrected estimation in causal mediation analysis

This repository provides reproducible R project for the manuscript **“Bias-corrected estimation in causal mediation analysis”** by *Jaeho Jeong, Jongho Im, and Young Min Kim*.

---


## Overview


It contains all R scripts used in the manuscript, including Monte Carlo simulations (Section 4) and real-data applications (Section 5). It introduces two likelihood-based bias-correction methods (BC1 and BC2) for causal mediation analysis (CMA). These methods address **transformation-induced finite-sample bias** in estimating the natural direct effect (NDE), natural indirect effect (NIE), and mediation proportion (MP).

---

## Project Structure

```
BC.CMA/
├── BC.CMA.Rproj
├── renv.lock                 # Reproducible environment snapshot
├── README.md
│
├── functions/                # Utility functions commonly used
│   ├── 00.basic_functions.R
│   ├── 01.CC_functions.R
│   ├── 02.CB_functions.R
│   ├── 03.BC_functions.R
│   └── 04.BB_functions.R
│
├── Sec4.Simulation/          # Section 4: Monte Carlo simulations 
│   ├── CC_Simulation_CP.R    
│   ├── CC_Simulation_Table.R       
│   ├── CC_Simulation_TE.R          
│   ├── CB_Simulation_CP.R     
│   ├── CB_Simulation_Table.R        
│   ├── CB_Simulation_TE.R      
│   ├── BC_Simulation_CP.R   
│   ├── BC_Simulation_Table.R     
│   ├── BC_Simulation_TE.R        
│   ├── BB_Simulation_CP.R    
│   ├── BB_Simulation_Table.R      
│   ├── BB_Simulation_TE.R       
│   ├── Simulation_data/ 
│   └── Simulation_result/   
│
└── Sec5.Data_application/    # Section 5: Real-data applications
    ├── 01.BC_Data_application.R
    ├── 02.BB_Data_application.R
    └── Data_application_result/
```

---

## Setup & Reproducibility

All dependencies are managed through `renv`, which ensures that the same package versions used in the manuscript are installed.
However, since the number of required packages is small, we can simply install them manually for a quicker setup.


---

### **1. Download the Repository**

#### **Option 1 : Clone via Git**
```bash
git clone https://github.com/jaehojeong-knu/BC.CMA.git
cd BC.CMA
```

#### **Option 2: Download as ZIP**
1. On the GitHub page, click **“Code” → “Download ZIP.”**  
2. Unzip the file and keep all contents together under a single directory, for example:
   ```
   BC.CMA-main/
   ├── BC.CMA.Rproj
   ├── functions/
   ├── Sec4.Simulation/
   └── Sec5.Data_application/
   ```
3. Open **`BC.CMA.Rproj`** in RStudio.  
   This automatically sets the project root so that all relative paths work correctly.


### **2. Restore Required Packages**

To fully reproduce the environment, run:
```r
install.packages("renv")
renv::restore()
```

Key packages required for this project include:
```r
install.packages(c(
  "dplyr", "stringr", "data.table", "reshape2",
  "ggplot2", "psych", "boot",
  "medflex", "mediation", "detectseparation", "ggbreak"
))

library(dplyr)
library(reshape2)
library(stringr)
library(data.table)
library(ggplot2)
library(psych)
library(medflex)
library(mediation)
library(boot)
library(detectseparation)
library(ggbreak)
```


### **3. Run Simulation Studies (Section 4)**

Each simulation scenario can be executed independently:
```r
source("./Sec4.Simulation/01.CC_Simulation_Table.R")  # Subsection 4.1 Table 1
source("./Sec4.Simulation/01.CC_Simulation_TE.R")     # Subsection 4.1 Figure 2
source("./Sec4.Simulation/02.CB_Simulation_Table.R")  # Subsection 4.2 Table 2
source("./Sec4.Simulation/02.CB_Simulation_TE.R")     # Subsection 4.2 Figure 3
source("./Sec4.Simulation/03.BC_Simulation_Table.R")  # Subsection 4.3 Table 3
source("./Sec4.Simulation/03.BC_Simulation_TE.R")     # Subsection 4.3 Figure 4
source("./Sec4.Simulation/04.BB_Simulation_Table.R")  # Subsection 4.4 Table 4
source("./Sec4.Simulation/04.BB_Simulation_TE.R")     # Subsection 4.4 Figure 5
```

```r
source("./Sec4.Simulation/01.CC_Simulation_CP.R")  # Supplementary Table 1
source("./Sec4.Simulation/01.CC_Simulation_CP.R")     # Supplementary Table 1
source("./Sec4.Simulation/02.CB_Simulation_CP.R")  # Supplementary Table 2
source("./Sec4.Simulation/02.CB_Simulation_CP.R")     # Supplementary Table 2
```

Simulation results are automatically saved under:
```
./Sec4.Simulation/Simulation_result/
```


### **4. Run Real-Data Applications (Section 5)**

Run the following scripts for real-data analyses:
```r
source("./Sec5.Data_application/01.BC_Data_application.R")  # Subsection 5.1
source("./Sec5.Data_application/02.BB_Data_application.R")  # Subsection 5.2
```

Outputs are automatically saved under:
```
./Sec5.Data_application/Data_application_result/
```

---

## License

This project is licensed under the **MIT License**.  
You are free to use, modify, and distribute this code with appropriate citation.

---

## Contact

**Jaeho Jeong**  
Ph.D. Candidate, Department of Statistics  
Kyungpook National University (KNU), South Korea  
E-mail: jaeho.jeong@knu.ac.kr  
