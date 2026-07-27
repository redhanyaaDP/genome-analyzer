//Index Sorted. Time display Sorted
//Align time display table


#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <time.h>

#define MAX_SEQ 10
#define MAX_LEN 1000

/* ---------------- PRIMARY DATABASE ---------------- */

/* ---------------- FULL CODON DATABASE ---------------- */

typedef struct {
    char codon[4];
    char amino;          // Single letter
    char name[20];       // Full amino acid name
    char property[20];   // Type (Nonpolar, Polar, etc.)
} Codon;

Codon codonDB[] = {
    {"ATA",'I',"Isoleucine","Nonpolar"},
    {"ATC",'I',"Isoleucine","Nonpolar"},
    {"ATT",'I',"Isoleucine","Nonpolar"},
    {"ATG",'M',"Methionine","Start"},

    {"ACA",'T',"Threonine","Polar"},
    {"ACC",'T',"Threonine","Polar"},
    {"ACG",'T',"Threonine","Polar"},
    {"ACT",'T',"Threonine","Polar"},

    {"AAC",'N',"Asparagine","Polar"},
    {"AAT",'N',"Asparagine","Polar"},
    {"AAA",'K',"Lysine","Basic"},
    {"AAG",'K',"Lysine","Basic"},

    {"AGC",'S',"Serine","Polar"},
    {"AGT",'S',"Serine","Polar"},
    {"AGA",'R',"Arginine","Basic"},
    {"AGG",'R',"Arginine","Basic"},

    {"CTA",'L',"Leucine","Nonpolar"},
    {"CTC",'L',"Leucine","Nonpolar"},
    {"CTG",'L',"Leucine","Nonpolar"},
    {"CTT",'L',"Leucine","Nonpolar"},

    {"CCA",'P',"Proline","Nonpolar"},
    {"CCC",'P',"Proline","Nonpolar"},
    {"CCG",'P',"Proline","Nonpolar"},
    {"CCT",'P',"Proline","Nonpolar"},

    {"CAC",'H',"Histidine","Basic"},
    {"CAT",'H',"Histidine","Basic"},
    {"CAA",'Q',"Glutamine","Polar"},
    {"CAG",'Q',"Glutamine","Polar"},

    {"CGA",'R',"Arginine","Basic"},
    {"CGC",'R',"Arginine","Basic"},
    {"CGG",'R',"Arginine","Basic"},
    {"CGT",'R',"Arginine","Basic"},

    {"GTA",'V',"Valine","Nonpolar"},
    {"GTC",'V',"Valine","Nonpolar"},
    {"GTG",'V',"Valine","Nonpolar"},
    {"GTT",'V',"Valine","Nonpolar"},

    {"GCA",'A',"Alanine","Nonpolar"},
    {"GCC",'A',"Alanine","Nonpolar"},
    {"GCG",'A',"Alanine","Nonpolar"},
    {"GCT",'A',"Alanine","Nonpolar"},

    {"GAC",'D',"Aspartic Acid","Acidic"},
    {"GAT",'D',"Aspartic Acid","Acidic"},
    {"GAA",'E',"Glutamic Acid","Acidic"},
    {"GAG",'E',"Glutamic Acid","Acidic"},

    {"GGA",'G',"Glycine","Nonpolar"},
    {"GGC",'G',"Glycine","Nonpolar"},
    {"GGG",'G',"Glycine","Nonpolar"},
    {"GGT",'G',"Glycine","Nonpolar"},

    {"TCA",'S',"Serine","Polar"},
    {"TCC",'S',"Serine","Polar"},
    {"TCG",'S',"Serine","Polar"},
    {"TCT",'S',"Serine","Polar"},

    {"TTC",'F',"Phenylalanine","Nonpolar"},
    {"TTT",'F',"Phenylalanine","Nonpolar"},
    {"TTA",'L',"Leucine","Nonpolar"},
    {"TTG",'L',"Leucine","Nonpolar"},

    {"TAC",'Y',"Tyrosine","Polar"},
    {"TAT",'Y',"Tyrosine","Polar"},
    {"TAA",'*',"Stop","Stop"},
    {"TAG",'*',"Stop","Stop"},

    {"TGC",'C',"Cysteine","Polar"},
    {"TGT",'C',"Cysteine","Polar"},
    {"TGA",'*',"Stop","Stop"},
    {"TGG",'W',"Tryptophan","Nonpolar"}
};

int codonCount = sizeof(codonDB) / sizeof(codonDB[0]);

/* ---------------- MOTIF DATABASE ---------------- */

typedef struct {
    char motif[30];
    char name[100];
} Motif;

Motif motifDB[] = {

    /* PROMOTER REGIONS */
    {"TATAAA", "TATA Box (Eukaryotic Promoter)"},
    {"TATAAT", "Pribnow Box (-10 Bacterial Promoter)"},
    {"TTGACA", "-35 Bacterial Promoter Region"},
    {"GGCCAATCT", "CAAT Box (Promoter)"},
    {"GGGCGG", "GC Box (SP1 Binding Site)"},

    /* TRANSCRIPTION FACTOR BINDING SITES */
    {"GATA", "GATA Binding Site"},
    {"CACGTG", "E-box (bHLH Binding Site)"},
    {"TGACGTCA", "CRE (cAMP Response Element)"},
    {"ATTTGCAT", "Octamer Motif (Oct-1 Binding)"},
    {"CCGCGG", "CpG Methylation Site"},
    {"CGCG", "CpG Island"},

    /* RNA PROCESSING SIGNALS */
    {"AATAAA", "Polyadenylation Signal"},
    {"ATTAAA", "Variant Polyadenylation Signal"},
    {"TTATTT", "AU-rich Element (mRNA Stability)"},

    /* RIBOSOME BINDING */
    {"AGGAGG", "Shine-Dalgarno Sequence (Prokaryotes)"},

    /* RESTRICTION ENZYME SITES */
    {"GAATTC", "EcoRI Restriction Site"},
    {"AAGCTT", "HindIII Restriction Site"},
    {"GGATCC", "BamHI Restriction Site"},
    {"TCTAGA", "XbaI Restriction Site"},
    {"GCGGCCGC", "NotI Restriction Site"},
    {"CCCGGG", "SmaI Restriction Site"},
    {"CTGCAG", "PstI Restriction Site"},
    {"GGTACC", "KpnI Restriction Site"},

    /* REPETITIVE / STRUCTURAL MOTIFS */
    {"ATATAT", "AT-rich Repeat Region"},
    {"GCGCGC", "GC-rich Repeat Region"},
    {"AAAAAA", "Poly-A Region"},
    {"TTTTTT", "Poly-T Region"},

    /* IMMUNE / VIRAL RELATED MOTIFS */
    {"TTTTGGTTTT", "Telomeric Repeat-like Sequence"},
    {"GGGTTAGGG", "Telomere Repeat (Human-like)"},
    {"CACACACA", "Microsatellite Repeat"},

    /* SYNTHETIC / COMMON PATTERNS */
    {"ATGCGT", "Synthetic Binding Motif"},
    {"CGTACG", "Palindrome-like Motif"},
    {"GATC", "Methylation-sensitive Site"},
    {"CTCF", "CTCF Binding Motif"}

};

int motifCount = sizeof(motifDB) / sizeof(motifDB[0]);

/* ---------------- VIRUS DATABASE ---------------- */

typedef struct {
    char signature[60];
    char name[100];
} Virus;

Virus virusDB[] = {
    {"GATTACA", "Example Virus A"},
    {"TTGGCCA", "Example Virus B"},
    {"AACCGGTT", "Example Virus C"},
    {"ATGAAATTTGGG", "Retrovirus Signature"},
    {"CGTACGATCGTA", "Synthetic Viral Pattern"},

    {"ATGTTTGTTTTTCTTGTTTTA", "SARS-like Coronavirus Fragment"},
    {"TTTGGTTTACAGGTAACAAAC", "Influenza A Signature"},
    {"GGGAAATTCCC", "HIV Conserved Region"},
    {"ATGCGTACGTAGCTAGCTA", "Adenovirus Pattern"},
    {"CGGCGGCGGCGG", "HPV GC-rich Region"},
    {"TTATGTTTCTTCTTGCTT", "Dengue Virus Segment"},
    {"ATGAGTCTTCTAACCGAGG", "Zika Virus Fragment"},
    {"GGTTTTGGAGGTTT", "Hepatitis B Signature"},
    {"ATGGAGAGCCTTGTTCTC", "Ebola Virus Fragment"},
    {"TGCATGCAAAATGGGCA", "Rabies Virus Pattern"},
    {"GATC", "Common Viral Repeat Signature"},
    {"CGAT", "Reverse Viral Repeat"},
    {"TCGA", "Complement Viral Pattern"},
    {"TATA", "Viral Promoter-like Sequence"},
    {"ATCGAT", "Synthetic Viral Fragment"}
};

int virusCount = sizeof(virusDB) / sizeof(virusDB[0]);

/* ---------------- FUNCTION DECLARATIONS ---------------- */

void toUpperCase(char *str);
int isValidDNA(char *str);
void printIndexOnce(char sequences[][MAX_LEN], int n, char *pattern);
void calculatePercentage(char sequences[][MAX_LEN], int n);
void mutationAnalyzer(char sequences[][MAX_LEN], int n);
void codonTranslator(char *sequence);
void motifFinder(char *sequence);
void virusSignatureDetector(char *sequence);
void suggestSimilarPatternsAll(char sequences[][MAX_LEN], int n, char *pattern);

void KMPSearch(char *txt, char *pat);
void computeLPS(char *pat, int M, int *lps);
void rabinKarp(char *txt, char *pat);

/* ---------------- MAIN ---------------- */

int main()
{
    int n, choice;
    char sequences[MAX_SEQ][MAX_LEN];
    char pattern[MAX_LEN];

    double naiveTime[MAX_SEQ]={0}, kmpTime[MAX_SEQ]={0}, rkTime[MAX_SEQ]={0};

    printf("Enter number of genome sequences: ");
    scanf("%d",&n);
    getchar();

    for(int i=0;i<n;i++)
    {
        printf("Enter genome sequence %d: ",i+1);
        fgets(sequences[i],MAX_LEN,stdin);
        sequences[i][strcspn(sequences[i],"\n")] = 0;

        toUpperCase(sequences[i]);

        if(!isValidDNA(sequences[i]))
        {
            printf("Invalid DNA sequence!\n");
            return 0;
        }
    }

    printf("Enter pattern: ");
    fgets(pattern,MAX_LEN,stdin);
    pattern[strcspn(pattern,"\n")] = 0;
    toUpperCase(pattern);

    if(!isValidDNA(pattern))
    {
        printf("Invalid Pattern!\n");
        return 0;
    }

    printf("\nChoose Algorithm:\n1. Naive\n2. KMP\n3. Rabin-Karp\n4. All\nChoice: ");
    scanf("%d",&choice);

    /* -------- PRINT INDEX ONLY ONCE -------- */

    printf("\n------ PATTERN MATCH RESULTS ------\n");
    printIndexOnce(sequences,n,pattern);

    /* -------- TIMING TABLE -------- */

        /* -------- TIMING CALCULATION -------- */

    for(int i=0;i<n;i++)
    {
        if(choice==1 || choice==4)
        {
            clock_t s=clock();
            strstr(sequences[i],pattern);
            clock_t e=clock();
            naiveTime[i]=(double)(e-s)/CLOCKS_PER_SEC;
        }

        if(choice==2 || choice==4)
        {
            clock_t s=clock();
            KMPSearch(sequences[i],pattern);
            clock_t e=clock();
            kmpTime[i]=(double)(e-s)/CLOCKS_PER_SEC;
        }

        if(choice==3 || choice==4)
        {
            clock_t s=clock();
            rabinKarp(sequences[i],pattern);
            clock_t e=clock();
            rkTime[i]=(double)(e-s)/CLOCKS_PER_SEC;
        }
    }

    /* -------- DISPLAY TABLE (ROW FORMAT) -------- */

    printf("\n------ TIMING TABLE ------\n");
    printf("Seq\t\tNaive\t\tKMP\t\tRabin-Karp\n");

    for(int i=0;i<n;i++)
    {
        printf("Seq%d\t\t",i+1);

        if(choice==1 || choice==4)
            printf("%f\t",naiveTime[i]);
        else printf("-\t\t");

        if(choice==2 || choice==4)
            printf("%f\t",kmpTime[i]);
        else printf("-\t\t");

        if(choice==3 || choice==4)
            printf("%f",rkTime[i]);
        else printf("-");

        printf("\n");
    }

    /* -------- TOTAL TIME -------- */

    double totalNaive=0,totalKMP=0,totalRK=0;

    for(int i=0;i<n;i++)
    {
        totalNaive+=naiveTime[i];
        totalKMP+=kmpTime[i];
        totalRK+=rkTime[i];
    }

    printf("\nTotal\t\t");

    if(choice==1 || choice==4) printf("%f\t",totalNaive);
    else printf("-\t\t");

    if(choice==2 || choice==4) printf("%f\t",totalKMP);
    else printf("-\t\t");

    if(choice==3 || choice==4) printf("%f",totalRK);
    else printf("-");

    printf("\n");

    /* -------- OPTIMAL ALGORITHM -------- */

    char optimal[20] = "KMP";  // default

    if(choice==4)
    {
        if(totalNaive==totalKMP && totalKMP==totalRK)
            strcpy(optimal,"KMP");
        else
        {
            double min = 1e9;

            if(totalNaive < min){ min = totalNaive; strcpy(optimal,"Naive"); }
            if(totalKMP   < min){ min = totalKMP;   strcpy(optimal,"KMP"); }
            if(totalRK    < min){ min = totalRK;    strcpy(optimal,"Rabin-Karp"); }
        }
    }
    else if(choice==1) strcpy(optimal,"Naive");
    else if(choice==2) strcpy(optimal,"KMP");
    else if(choice==3) strcpy(optimal,"Rabin-Karp");

    printf("\nOptimal Algorithm: %s\n", optimal);

    printf("\n------ BASE COMPOSITION ------\n");
    calculatePercentage(sequences,n);

    printf("\n------ MUTATION ANALYSIS ------\n");
    mutationAnalyzer(sequences,n);

    printf("\n------ CODON TRANSLATION ------\n");
    codonTranslator(sequences[0]);

    printf("\n------ MOTIF DETECTION ------\n");
    motifFinder(sequences[0]);

    printf("\n------ VIRUS DETECTION ------\n");
    virusSignatureDetector(sequences[0]);

    printf("\n------ APPROX MATCH ------\n");
    suggestSimilarPatternsAll(sequences,n,pattern);

    return 0;
}

/* ---------------- PRINT INDEX ONCE ---------------- */

void printIndexOnce(char sequences[][MAX_LEN], int n, char *pattern)
{
    for(int i=0;i<n;i++)
    {
        char *pos = sequences[i];
        int found = 0;

        printf("Sequence %d : ", i+1);

        while((pos = strstr(pos, pattern)) != NULL)
        {
            printf("%ld ", pos - sequences[i]);
            pos++;  // move forward to find next match
            found = 1;
        }

        if(!found)
            printf("Not Found");

        printf("\n");
    }
}

/* ---------------- UTILITY ---------------- */

void toUpperCase(char *str)
{
    for(int i=0;str[i];i++)
        str[i]=toupper(str[i]);
}

int isValidDNA(char *str)
{
    for(int i=0;str[i];i++)
        if(str[i]!='A' && str[i]!='T' && str[i]!='G' && str[i]!='C')
            return 0;
    return 1;
}

/* ---------------- BASE % ---------------- */

void calculatePercentage(char sequences[][MAX_LEN], int n)
{
    printf("Seq\tLen\tA%%\tG%%\tT%%\tC%%\n");

    for(int i=0;i<n;i++)
    {
        int A=0,G=0,T=0,C=0,len=strlen(sequences[i]);

        for(int j=0;j<len;j++)
        {
            if(sequences[i][j]=='A') A++;
            else if(sequences[i][j]=='G') G++;
            else if(sequences[i][j]=='T') T++;
            else if(sequences[i][j]=='C') C++;
        }

        printf("%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\n",
               i+1,len,
               (A*100.0)/len,(G*100.0)/len,
               (T*100.0)/len,(C*100.0)/len);
    }
}

/* ---------------- MUTATION ---------------- */

void mutationAnalyzer(char sequences[][MAX_LEN], int n)
{
    if(n < 2) return;

    char *ref = sequences[0];

    for(int i = 1; i < n; i++)
    {
        int len1 = strlen(ref);
        int len2 = strlen(sequences[i]);
        int minLen = (len1 < len2) ? len1 : len2;

        int diff = 0;

        printf("Seq1 vs Seq%d : ", i+1);

        for(int j = 0; j < minLen; j++)
        {
            if(ref[j] != sequences[i][j])
            {
                printf("%d ", j);   // print mutation index
                diff++;
            }
        }

        /* Handle extra length (insertion/deletion cases) */
        if(len1 != len2)
        {
            for(int j = minLen; j < (len1 > len2 ? len1 : len2); j++)
            {
                printf("%d ", j);
                diff++;
            }
        }

        if(diff == 0)
            printf("No mutations");
        else
            printf("(%d mutations)", diff);

        printf("\n");
    }
}

/* ---------------- CODON ---------------- */

void codonTranslator(char *seq)
{
    printf("Protein: ");

    for(int i=0;i<strlen(seq)-2;i+=3)
    {
        int found=0;

        for(int j=0;j<codonCount;j++)
        {
            if(strncmp(&seq[i], codonDB[j].codon, 3)==0)
            {
                printf("%c", codonDB[j].amino);

                if(codonDB[j].amino=='*')
                    return;

                found=1;
                break;
            }
        }

        if(!found) printf("X");
    }

    printf("\n");
}

/* ---------------- MOTIF ---------------- */

void motifFinder(char *seq)
{
    for(int i=0;i<motifCount;i++)
    {
        if(strstr(seq, motifDB[i].motif))
        {
            printf("Motif Found: %s (%s)\n",
                   motifDB[i].motif,
                   motifDB[i].name);
        }
    }
}

/* ---------------- VIRUS ---------------- */

void virusSignatureDetector(char *seq)
{
    for(int i=0;i<virusCount;i++)
    {
        if(strstr(seq, virusDB[i].signature))
        {
            printf("Virus Detected: %s [%s]\n",
                   virusDB[i].signature,
                   virusDB[i].name);
        }
    }
}

/* ---------------- APPROX ---------------- */

void suggestSimilarPatternsAll(char sequences[][MAX_LEN], int n, char *pattern)
{
    for(int k=0;k<n;k++)
    {
        int lenS=strlen(sequences[k]), lenP=strlen(pattern);

        for(int i=0;i<=lenS-lenP;i++)
        {
            int mismatch=0;

            for(int j=0;j<lenP;j++)
                if(sequences[k][i+j]!=pattern[j]) mismatch++;

            if(mismatch<=3 && mismatch>0)
                printf("Seq%d Index %d (%d mismatches)\n",k+1,i,mismatch);
        }
    }
}

/* ---------------- KMP ---------------- */

void computeLPS(char *pat, int M, int *lps)
{
    int len=0; lps[0]=0;

    for(int i=1;i<M;)
    {
        if(pat[i]==pat[len])
            lps[i++]=++len;
        else if(len!=0)
            len=lps[len-1];
        else
            lps[i++]=0;
    }
}

void KMPSearch(char *txt, char *pat)
{
    int M=strlen(pat), N=strlen(txt), lps[M];
    computeLPS(pat,M,lps);

    int i=0,j=0;

    while(i<N)
    {
        if(pat[j]==txt[i]) { i++; j++; }
        if(j==M) j=lps[j-1];
        else if(i<N && pat[j]!=txt[i])
        {
            if(j!=0) j=lps[j-1];
            else i++;
        }
    }
}

/* ---------------- RABIN-KARP ---------------- */

void rabinKarp(char *txt, char *pat)
{
    int d=256,q=101;
    int M=strlen(pat), N=strlen(txt);
    int p=0,t=0,h=1;

    for(int i=0;i<M-1;i++) h=(h*d)%q;

    for(int i=0;i<M;i++)
    {
        p=(d*p+pat[i])%q;
        t=(d*t+txt[i])%q;
    }

    for(int i=0;i<=N-M;i++)
    {
        if(p==t)
        {
            int j;
            for(j=0;j<M;j++)
                if(txt[i+j]!=pat[j]) break;
        }

        if(i<N-M)
        {
            t=(d*(t-txt[i]*h)+txt[i+M])%q;
            if(t<0) t+=q;
        }
    }
}
