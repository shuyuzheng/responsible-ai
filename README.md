# AI coding agent workshop: setup guide

In this workshop, each participant works on their own cloud Linux machine with **GitHub Codespaces**. You do not need to install Python, R or bioinformatics tools on your laptop. You only need a GitHub account and a web browser.

Your machine comes with:

- Bioinformatics tools: samtools, bcftools (with the liftover plugin), UCSC liftOver, tabix, bgzip, bedtools, PLINK 1.9, PLINK 2 and CrossMap
- R with the packages data.table, ggplot2, qqman and testthat
- Python 3 with numpy, scipy, pandas, statsmodels, scikit-learn, matplotlib, seaborn, JupyterLab, pytest and pysam
- Coding agents for the terminal: Claude Code, Codex and OpenCode
- Coding agents in VS Code: **Cline**, **Claude Code** and **Codex**. UiO participants connect Cline to **GPT UiO** (Step 6).

All tools are ready to use. You do not need to activate an environment.

**Status of the coding agents:**

| Agent | Where | Status |
| --- | --- | --- |
| Cline with GPT UiO | VS Code | Tested. This guide shows how to set it up (Step 6). |
| Claude Code | Terminal and VS Code | Installed, not tested. Needs your own Anthropic account. |
| Codex | Terminal and VS Code | Installed, not tested. Needs your own OpenAI account. |
| OpenCode | Terminal | Installed, not tested. |

We recommend Cline with GPT UiO for the workshop.

Please complete steps 1 to 6 **before the workshop**. The first build takes about 5 to 10 minutes.

---

## Before you start

- A **personal** GitHub account. Create one at [github.com](https://github.com/) if you do not have one.
- A web browser (Chrome, Edge or Firefox).
- For Step 6: a UiO account with access to [GPT UiO](https://gpt.uio.no).

**About cost:** GitHub gives every personal account a free monthly quota for Codespaces. On the 2-core machine that we use, this is about **60 hours per month**. If you use all of the quota and have no payment method on your account, GitHub stops your codespace. It does not charge you.

---

## Step 1: Create your own repository from the template

1. Go to **https://github.com/datngu/workshop-template**.
2. Click **Use this template**, then click **Create a new repository**.

<img src="docs/images/01-create-from-template.png" alt="Create a new repository from the template" width="600">

Do **not** select **Open in a codespace**. If you use that option, your work is not saved to a repository, and you can lose it.

---

## Step 2: Name your repository

1. Make sure that **Owner** shows your own GitHub account.
2. In **Repository name**, type a name, for example `workshop-yourname`.
3. You can make the repository public or private.

<img src="docs/images/02-repository-name.png" alt="Type a repository name" width="700">

4. Leave all other settings as they are. Scroll down and click **Create repository**.

<img src="docs/images/03-create-repository.png" alt="Click Create repository" width="700">

---

## Step 3: Create your codespace

In **your new repository**:

1. Click the green **Code** button.
2. Select the **Codespaces** tab.
3. Click **Create codespace on main**.

<img src="docs/images/04-create-codespace.png" alt="Create a codespace" width="560">

A new browser tab opens with VS Code. The first build installs all tools and takes about 5 to 10 minutes. Wait until the terminal shows **Finished configuring codespace**.

Setup also clones the workshop materials into `OBiWoW-2026-responsible-ai/` at the root of your repository. This is a separate Git repository. If it is missing, see [Troubleshooting](#troubleshooting).

---

## Step 4: Trust the folder

When VS Code asks *"Do you trust the authors of the files in this folder?"*, click **Trust Folder & Continue**.

<img src="docs/images/05-trust-folder.png" alt="Trust the folder" width="500">

---

## Step 5: Check your environment

Click the **+** icon in the terminal panel to open a new terminal. Copy these commands, paste them into the terminal, and press Enter:

```sh
which python
python --version
python -c "import pytest, pysam; print('pytest', pytest.__version__, 'pysam', pysam.__version__)"
samtools --version | head -1
bcftools --version | head -1
plink --version
plink2 --version
R --version | head -1
Rscript -e 'cat("testthat", as.character(packageVersion("testthat")), "\n")'
CrossMap --version
bcftools plugin -l | grep liftover
command -v liftOver
claude --version
codex --version
opencode --version
cat ~/setup-warnings.txt
```

<img src="docs/images/06-check-environment.png" alt="Check the environment" width="800">

Your output must look like the image above:

- The first line is `/home/vscode/.venv/bin/python`.
- Each tool prints a version number.
- The liftover line prints `liftover`.
- `command -v liftOver` prints `/usr/local/bin/liftOver`.
- The last line says `No such file or directory`. This is correct. It means that the setup had no warnings.

If a command fails, see [Troubleshooting](#troubleshooting).

---

## Step 6: Set up Cline with GPT UiO

Cline is a coding agent inside VS Code.
It can read your files, write code and run commands in the terminal.
In this step, you connect Cline to GPT UiO.

### 6a. Copy your GPT UiO API key

1. Go to **https://gpt.uio.no** and log in with your UiO account.
2. Open **My API keys**. The page **API keys and costs** opens.
3. Keep the tab **Up to red data** selected.
4. Click the copy icon (**Copy API key**) next to your API key.

<img src="docs/images/08-gpt-uio-api-key.png" alt="Copy the API key" width="550">

Your API key is a password.
Do not share it, and do not write it in your code or in Git.

### 6b. Connect Cline to GPT UiO

Cline is already installed in your codespace.

1. Click the **Cline** icon (a small robot) in the Activity Bar on the left.
2. If Cline asks how you want to start, select the option to **use your own API key**.
3. In **API Provider**, select **OpenAI Compatible**.
4. In **Base URL**, type `https://gpt.uio.no/api/v1`.
5. In **OpenAI Compatible API Key**, paste the key from 6a.
6. In **Model ID**, open the list and select a model.
   GPT UiO gives you more than one model, for example **GPT-OSS 120B** and **GLM-5.3**.
   You can use the one you prefer.
7. Click **Continue**.

<img src="docs/images/09-cline-configure.png" alt="Configure Cline with GPT UiO" width="360">

### 6c. Test Cline

1. Click **Auto-approve** above the chat box, and tick **Execute commands**.
   Then Cline can run commands without asking you each time.
2. Copy this prompt into the chat box:

```text
Run "samtools --version" and "python --version" in the terminal, and tell me the versions.
```

3. Make sure that **Act** is selected, then press Enter.

<img src="docs/images/10-cline-act-mode.png" alt="Tick Execute commands, type the prompt, select Act" width="480">

4. Cline runs the commands and replies with the version numbers.

If Cline replies with the versions, Cline works.
If you see an error, see [Troubleshooting](#troubleshooting).

**Tip:** By default, Cline opens in the sidebar on the left.
You can drag the Cline icon to the **Chat** panel on the right side of VS Code.
Then you can see your files and Cline at the same time.

![Cline in the codespace](docs/images/12-cline-in-codespace.png)

**Your setup is now complete.** Stop your codespace until the workshop (see [Stop your codespace](#stop-your-codespace-when-you-finish)).

---

## Working in your codespace

### Workshop materials

The `OBiWoW-2026-responsible-ai/` folder is a separate clone of the [workshop repository](https://github.com/ofrei-lab/OBiWoW-2026-responsible-ai). When the organizers announce an update, run this command from the root of your repository:

```sh
git -C OBiWoW-2026-responsible-ai pull --ff-only
```

Keep your own analysis code and other work outside this folder, in your own repository. The materials folder is ignored by your repository's Git configuration; changes inside it are not included when you commit your own work. Setup leaves an existing folder untouched and does not update it automatically.

### Your work

Your codespace is a normal Linux machine. You can:

- Run code in the terminal, for example `python script.py`, `Rscript analysis.R` or `plink ...`.
- Open images, PDFs and Jupyter notebooks (`.ipynb`) in the Explorer panel on the left.
- Install more Python packages with `pip install`, and system tools with `sudo apt install`.

**Save your work to GitHub** often:

```sh
git add .
git commit -m "Describe your change"
git push
```

Git is already connected to your GitHub account. You do not need to set up SSH keys or tokens.

**Important:**

- Keep your code and data in `/workspaces/<your-repo-name>`. Files and packages outside this folder can be lost if the codespace is rebuilt.
- Use **public or synthetic data only**. Do not upload sensitive or personal data to Codespaces.
- **Never** write API keys or passwords in your code or commit them to Git.

---

## Optional: use VS Code on your laptop

If you prefer VS Code on your laptop instead of the browser:

1. Install [VS Code](https://code.visualstudio.com/) and the **GitHub Codespaces** extension.
2. Press `Ctrl+Shift+P` (Mac: `Cmd+Shift+P`) and select **Codespaces: Connect to Codespace**.
3. Sign in to GitHub and select your codespace.

The code still runs in the cloud. Only the editor runs on your laptop.

---

## Stop your codespace when you finish

A running codespace uses your free quota. **Closing the browser tab does not stop it immediately.** It continues to run for up to 30 minutes.

To stop it:

1. Go to **https://github.com/codespaces**.
2. Click **⋯** next to your codespace.
3. Click **Stop codespace**.

<img src="docs/images/07-stop-codespace.png" alt="Stop the codespace" width="650">

You can also stop it from VS Code: press `Ctrl+Shift+P` (Mac: `Cmd+Shift+P`) and select **Codespaces: Stop Current Codespace**.

When you stop a codespace, your files and installed tools stay. To start it again, go to **https://github.com/codespaces** and click your codespace.

**Tip:** Set a shorter idle timeout (for example 15 minutes) at **https://github.com/settings/codespaces** → **Default idle timeout**.

---

## Troubleshooting

**The workshop materials folder is missing**

From the root of your repository, run:

```sh
git clone https://github.com/ofrei-lab/OBiWoW-2026-responsible-ai.git
```

If the folder already exists, inspect it before taking any action; setup will not overwrite it. The clone requires network access and permission to read the workshop repository. If cloning or pulling fails, contact the organizers.

**A tool shows `command not found`**
The setup can still be running. Wait until the build is complete, then open a new terminal (click **+** in the terminal panel). Also run `cat ~/setup-warnings.txt` to see if a package failed to install.

**The codespace build failed**
Press `Ctrl+Shift+P` (Mac: `Cmd+Shift+P`) and select **Codespaces: View Creation Log**. Send a screenshot of the error to the workshop organizers.

**An analysis is too slow or runs out of memory**
Go to **https://github.com/codespaces**, click **⋯** next to your codespace, and select **Change machine type**. Select the 4-core machine. This uses your quota twice as fast, so change back when you finish.

**Cline shows an error from GPT UiO**

- `401` or `Unauthorized`: the API key is wrong. Copy it again from **My API keys** at https://gpt.uio.no.
- `Model not found` or `404`: the Model ID is wrong. Select the model again from the **Model ID** list.
- Connection error: make sure the Base URL is exactly `https://gpt.uio.no/api/v1`.

To change the settings, click the gear icon at the top of the Cline panel.

**I cannot see the Cline icon**
The codespace can still be setting up. Wait until the build is complete, then reload the browser tab.

**GitHub says that you have used all of your quota**
Contact the workshop organizers.
