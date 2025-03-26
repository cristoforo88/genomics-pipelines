cat > README.md <<'EOF'
## 📂 Pipelines in this repo

- `gatk-svd/` – GATK best-practices pipeline for somatic short variant discovery (SNPs and INDELs)

---

## 🔐 Access to Private GitHub Repo

This repository is **private**. Each user who wants to use or run this pipeline must:

1. Be **added as a collaborator** to the repository.
   - The repo owner can add you via GitHub → Settings → Manage access → Invite a collaborator.
2. Create their own **GitHub Fine-Grained Personal Access Token (PAT)**.
3. Configure Nextflow to authenticate using their token.

---

## 🔧 Nextflow Setup

### Step 1: Generate a GitHub Fine-Grained Token

- Go to [https://github.com/settings/personal-access-tokens](https://github.com/settings/personal-access-tokens)
- Click **"Generate new token (fine-grained)"**
- Set:
  - **Repository access** → *Only select repositories* → choose `genomics-pipelines`
  - **Permissions** → at least `Contents: Read`

Copy and store your token safely. You will need it below.

---

### Step 2: Configure `scm` for GitHub authentication

Create or edit this file:

```bash
~/.nextflow/scm
providers {
  github {
    user = '<your_own_github_username>'
    token = '<your_own_personal_access_token>'
  }
}
```


# Grab the pipeline from gitlab
```bash
nextflow pull cristoforo88/genomics-pipelines
```

# Run the pipeline with normal
```bash
nextflow run cristoforo88/genomics-pipelines -main-script gatk-svd/main.nf \
  --project_dir /home/clonevo-cgrasso/biobank \
  --samplesheet /home/clonevo-cgrasso/biobank/20241105_samplesheet_vcf.tsv \
  --normal_available true \
  --nf_gatk_dir /home/clonevo-cgrasso/biobank/nf_gatk \
  --singularity_bind_path /home/clonevo-cgrasso/,/scratch,/project
```

# Run the pipeline without normal
```bash
nextflow run cristoforo88/genomics-pipelines -main-script gatk-svd/main.nf \
  --project_dir /home/clonevo-cgrasso/biobank \
  --samplesheet samplesheet.tsv \
  --normal_available false \
  --nf_gatk_dir /home/clonevo-cgrasso/biobank/nf_gatk \
  --singularity_bind_path /home/clonevo-cgrasso/,/scratch,/project
```


# Prepare for VCF2MAF

```bash
# Add variant allele freq (VAF)
for p in *.vcf; do bcftools +fill-tags $p -Ov -o ${p/.vcf/.filled.vcf} -- -t VAF ; done

# Filter by ALT and VAF
for p in *filled.vcf; do bcftools view $p --max-alleles 2 -i 'N_PASS(AD[:1] >= 5) >= 1 && N_PASS(VAF >= 0.05) >= 1' -o ${p/.filled.vcf/.filled.ad5.vaf5e-2.vcf} ; done

#for p in *filled.vcf; do bcftools view $p --max-alleles 2 -i 'N_PASS(AD[:1] >= 5) >= 1 && N_PASS(VAF >= 0.05) >= 1'  | bcftools +ad-bias - -- -t 1e-4 -s ${p%_*}_samples.txt -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%DP[\t%SAMPLE\t%AD\t%VAF]\n' > #${p%_*}_adbias_1e-4.tsv ; done
```

# VCF2MAF
Take the file `vcf2maf_from_samplesheet.py` from the code subdirectory and run it in the directory where the filtered VCF files are stored (typically VCF_filtered)
