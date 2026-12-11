# \# SPUDSIM

# 

# A mechanistic model of potato growth, development, and yield.

# Developed by the USDA‑ARS Adaptive Cropping Systems Laboratory.

# 

# \*\*\*

# 

# \## Overview

# 

# SPUDSIM is a mechanistic model of potato growth, development, and yield.  

# The crop system is written in \*\*C++\*\*, and the soil system is written in \*\*Fortran\*\*.  

# The crop model is integrated with \*\*2DSOIL\*\*, a two‑dimensional simulator of soil water and heat movement and solute transport.  

# 

# \*\*2DSOIL is the main driver model\*\*, calling the crop model as a subroutine.

# 

# The repository includes two subprojects:

# 

# \* \*\*Crop Source\*\*

# \* \*\*Soil Source\*\*

# 

# \*\*\*

# 

# \## Developers

# 

# \### Primary Developers

# 

# \* David Fleisher — USDA‑ARS

# \* Dennis Timlin — USDA‑ARS

# 

# \### Additional Contributors

# 

# \* Yang Yang — Dow Agrosciences \*(drought response)\*

# \* Jisung Jang — University of Nebraska \*(general crop model error checking)\*

# \* Annette Dathe — Cornell University \*(diffusive root model)\*

# \* Jong‑Ahn Chun — APEC Climate Center, Korea \*(CO₂ and water)\*

# \* Sahila Beegum — University of Nebraska \*(gas transport \& respiration)\*

# \* Wenguang Sun — Colorado State University \*(gas transport \& respiration)\*

# 

# The SPUDSIM community encourages \*\*responsible disclosure of vulnerabilities\*\* to improve security and reliability.

# 

# \*\*\*

# 

# \## Branch Structure

# 

# \* \*\*main\*\* — stable version  

# 

# \*\*To collaborate:\*\*

# 

# 1\. Fork the repository

# 2\. Create a feature branch

# 3\. Submit a pull request

# 

# \*\*\*

# 

# \## Building the Model

# 

# \### Windows Build (Visual Studio + Intel Fortran)

# 

# SPUDSIM builds successfully using:

# 

# \* \*\*Visual Studio Professional 2022\*\*

# \* \*\*Intel Fortran OneAPI‑2023.2\*\*

# 

# SPUDSIM was also successfully built in linux using:

# \* \*\*gfortran\*\*

# \* \*\*g++\*\*

# 

# Macros copy the compiled crop DLLs into the soil project's directory.  

# To ensure proper library linking, the directory structure must remain:

# 

# ```

# crop source/

# soil source/

# ```

# 

# \## Running the Model

# 

# More documentation is in preparation.  

# See \*\*how to run the model\*\* in the repository for details on:

# 

# \* Preparing input files

# \* Running the executable

# \* Command‑line usage

# 

# \*\*\*

# \## Excel Interface

# 

# An Excel‑based interface, including example input files, is available here:

# 

# 👉 <https://github.com/USDA-ARS-ACSL/ExcelInterface>

# 

# This interface supports the most recent SPUDSIM version.

# 

# \*\*\*

# 

# 

# \## License

# 

# \*CC0 1.0 Universal (Public Domain Dedication)

# \--------------------------------------------

# 

# To the extent possible under law, the authors have waived all copyright

# and related or neighboring rights to SPUDSIM. This work is published

# from the United States.

# 

# You may copy, modify, distribute, and perform the work, even for

# commercial purposes, all without asking permission.

# For full details, see: https://creativecommons.org/publicdomain/zero/1.0/\*

# 

# \## Updates Since 2025

# 

# | Date                      | Description                                                                               |

# | ------------------------- | ----------------------------------------------------------------------------------------- |

# 

# 

# 

# 

# \*\*\*

# \*\*\*

# 

# \## Vulnerability Disclosure Policy

# \*\*The community is explicitly encouraged to engage in the responsible disclosure of vulnerabilities to promote collaboration and improve code security.\*\*

# If you discover a security vulnerability, please report it responsibly:

# 1\.	\*\*Email:\*\* david.fleisher@usda.gov with subject "Security Vulnerability - Probit Tool"

# 1\.	\*\*Provide details:\*\* Description, steps to reproduce, potential impact

# 1\.	\*\*Confidential handling:\*\* We will respond within 48 hours

# 1\.	\*\*Recognition:\*\* Contributors acknowledged (with permission) after resolution

# 

# \*\*Please do not publicly disclose vulnerabilities until they have been addressed.\*\*

# \*\*Vulnerability Response Timeline\*\*

# When vulnerabilities are identified:

# \+	\*\*Critical vulnerabilities:\*\* Patched within 7 days or application taken offline

# \+	\*\*High vulnerabilities:\*\* Addressed within 14 days

# \+	\*\*Medium/Low vulnerabilities:\*\* Resolved within 30 days

# \+	\*\*Users notified:\*\* Via GitHub releases and repository notices

# \+	\*\*Workarounds provided:\*\* If immediate fixes are not possible

# \*\*If vulnerabilities cannot be timely resolved, a prominent warning will be added to this README and the application may be temporarily taken offline until fixes are implemented.\*\*

# 

# \## Contact

# 

# For questions, improvements, and collaboration, please open an issue or pull request on GitHub.

# 

# \*\*\*

# 

# 



