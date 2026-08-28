## Docker Installation Guide

### ️ Installation on Windows

#### 1. Download Docker Desktop
- Visit: [Docker Desktop for Windows](https://www.docker.com/products/docker-desktop/)  
- Download the installer (`Docker Desktop Installer.exe`).

#### 2. Install Docker Desktop
- Run the installer.  
- Follow the setup wizard.  
- When prompted, enable:  
  - **WSL 2** (Windows Subsystem for Linux 2)  
  - **Hyper-V** (if available)  

#### 3. Verify Installation
Open **PowerShell** or **Command Prompt** and run:
```powershell
docker --version
```
Open the docker desktop and complete the docker account creation/sign-in process.

To check if the docker engine is running, you can run the following command in PowerShell or Command Prompt:
```powershell
docker ps
```

###  Installation on Linux (Ubuntu/Debian)

1. Update your package list:
   ```bash
   sudo apt-get update
   ```
2. Install prerequisite packages:
   ```bash
   sudo apt-get install -y ca-certificates curl gnupg
    ```
3. Add Docker’s official GPG key
    ```bash
    sudo install -m 0755 -d /etc/apt/keyrings
    curl -fsSL https://download.docker.com/linux/ubuntu/gpg | sudo gpg --dearmor -o /etc/apt/keyrings/docker.gpg
    sudo chmod a+r /etc/apt/keyrings/docker.gpg
    ```
4. Set up the Docker repository:
   ```bash
   echo \
    "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] \
    https://download.docker.com/linux/ubuntu \
    $(lsb_release -cs) stable" | \
    sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
   ```
5. Install Docker Engine:
   ```bash
   sudo apt-get update
   sudo apt-get install -y docker-ce docker-ce-cli containerd.io docker-buildx-plugin docker-compose-plugin
   ```
6. Verify the installation:
   ```bash
   sudo docker --version
   ```