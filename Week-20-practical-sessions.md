# Alpha- and beta- diversity analyses
## 📌 Overview

In this practical, you will explore alpha- and beta-diversity patterns using the data you generated in previous sessions. 

To do this, you will first learn how to organise microbiome data into a **phyloseq** object and how to use the built-in functions that phyloseq offers for:

* data handling
* visualisation
* data transformation
* alpha- and beta-diversity estimation and visualisation
* and more.

You can find a complete phyloseq user guide [here](https://joey711.github.io/phyloseq/).

The sessions will be conducted in **R** and, therefore, during these practicals we will not work in the terminal as in previous sessions. Instead, we will use RStudio. To simplify the individual setup, package installation, and dependency management, we will use a Binder environment that allows us to run RStudio directly in the browser. 

To launch the Binder environment, go to the repository main page, switch to the **r-studio** branch, and follow the instructions. Once loaded, you will be able to work in an RStudio-like environment running in your browser, with the repository available as the working directory.

> ⚙️ **Working directory layout**
> ```
> week20_rmd_scripts
> ├── 01_build_and_explore_phyloseq_object.Rmd         # Script for the first session
> ├── 02_statistical_testing_of_alpha_diversity.Rmd    # Script for the second session
> └── 03_...                                           # Script for the third session
>
> data/
> ├── mag_table.tsv                      # Counts table with MAGs abundances in each sample
> ├── sample_data.tsv                    # Samples metadata
> ├── tax_table.tsv                      # MAGs taxonomic annotation 
> ├── gtdb_mag_tree.treee                # Phylogenetic tree for our MAGs
> └── phyloseq_augmented.rds/            # Phyloseq object
> ```


## 📂 1. Phyloseq

### Introduction to phyloseq

`phyloseq` is an R package specifically designed for the analysis and visualisation of microbiome data. It provides a unified framework to integrate different types of information commonly generated in microbial community studies, including taxonomic abundance tables, sample metadata, taxonomic classifications, and phylogenetic trees. By storing all these components within a single object, phyloseq simplifies data handling and allows users to perform downstream analyses such as diversity estimation, ordination, filtering, and visualisation in a consistent and reproducible way.


### 🔹 Step 1: Create the phyloseq object

In R, most functionality is organised into **packages**, which are collections of functions and tools designed for specific types of analyses. Before starting, we need to load the packages that we will use throughout the practical. 

In this session:

* `phyloseq` will be used to organise and analyse microbiome data.
* `tidyverse` provides a collection of useful packages for data manipulation and visualisation.
* `ape` contains tools for handling and visualising phylogenetic trees.

You can load packages in R using the `library()` function:

```
library(phyloseq)
library(tidyverse)
library(ape)
```

Once the packages are loaded, the first step is to load the independent files containing the different components of our microbiome dataset.

In this example, we will load:

* an abundance table (`otu_table.tsv`) containing MAG abundances across samples,
* a taxonomy table (`tax_table.tsv`) containing the taxonomic classification of each MAG,
* and a metadata table (`sample_data.tsv`) containing information associated with each sample.

```
# otu_table.tsv
# - first column: MAG IDs
# - remaining columns: samples
# - values: abundance values for each MAG in each sample

otu_df <- read.delim(
  file.path("data", "otu_table.tsv"),
  check.names = FALSE
)


# tax_table.tsv
# - first column: MAG IDs
# - remaining columns: taxonomy ranks

tax_df <- read.delim(
  file.path("data", "tax_table.tsv"),
  check.names = FALSE
)


# sample_data.tsv
# - first column: sample IDs
# - remaining columns: metadata variables

sample_df <- read.delim(
  file.path("data", "sample_data.tsv"),
  check.names = FALSE
)
```

Additionally, to fully explore the capabilities of phyloseq, we have included a phylogenetic tree linking the MAGs. Since the MAGs were taxonomically annotated with GTDB-Tk using the GTDB taxonomy, we can use the phylogenetic tree provided by GTDB as part of the resources distributed with each release: https://data.gtdb.aau.ecogenomic.org

```
# gtdb_mag_tree.tree
# - Newick tree
# - tip labels must match the MAG IDs used in the abundance table

tree <- ape::read.tree(file.path(data_dir, "gtdb_mag_tree.tree"))
```


Before creating the phyloseq object, we need to convert the imported data frames into the formats expected by phyloseq.

For the abundance and taxonomy tables, this means converting them into matrices while using the MAG identifiers as row names. Similarly, for the sample metadata table, sample identifiers must be set as row names.

```r
otu_mat <- otu_df %>%
  column_to_rownames("MAG") %>%
  as.matrix()

tax_mat <- tax_df %>%
  column_to_rownames("MAG") %>%
  as.matrix()

sample_tab <- sample_df %>%
  column_to_rownames("sample_id")
```


Once the data have been loaded and inspected, we can create the **phyloseq** object by combining all the required components: the abundance table, taxonomy table, sample metadata, and phylogenetic tree.

```r
ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  tax_table(tax_mat),
  sample_data(sample_tab),
  phy_tree(tree)
)

# Inspect the phyloseq object
ps
sample_variables(ps)
rank_names(ps)
sample_names(ps)
taxa_names(ps)
sample_sums(ps)
nsamples(ps)
ntaxa(ps)
phy_tree(ps)
```


### 🔹 Step 2: The reverse pathway

Now we have a single object containing all the available information. However, sometimes a phyloseq object may feel a bit like a black box, and we may want to extract its individual components or return to something closer to the original tables.

This is straightforward, as the original layers can always be recovered from the phyloseq object.

```r
# Extract the original layers from the phyloseq object
otu_table_df <- otu_table(ps) %>% data.frame()
taxonomy_df <- tax_table(ps) %>% data.frame()
metadata_df <- sample_data(ps) %>% data.frame()

```


Phyloseq also provides a convenient way to extract the data in long format, which is often easier to work with for plotting and statistical analysis. 
```
ps_long <- psmelt(ps)
head(ps_long)
```

The long-format table contains one row per taxon-sample combination, together with the associated taxonomy and sample metadata.


### 🔹 Step 3: Handling the data

One of the main advantages of phyloseq is that it provides a consistent framework to manipulate microbiome datasets while keeping abundance tables, taxonomy, metadata, and phylogenetic information synchronised. 

Below are a few examples of common operations that are frequently useful during microbiome analyses.

#### Subsetting samples

Samples can be filtered according to metadata variables. In this example, we keep only samples belonging to two body-site categories.

```
# Example 1: subset samples by a metadata variable
ps_gut <- subset_samples(
  ps,
  body_site %in% c("gut_adult", "gut_infant")
)

ps_gut
```

#### Subsetting taxa

Similarly, taxa can be filtered according to their taxonomy. Here, we retain only taxa classified within the class Clostridia.

```
# Example 2: keep only taxa belonging to a given taxonomic group
ps_species_named <- subset_taxa(
  ps,
  class == "Clostridia"
)
ps_species_named
```

#### Filtering low-depth samples

Low-depth samples are often removed prior to downstream analyses. In this example, we keep only samples with at least 30 of total abundance.

```
# Example 3: keep only samples above a sequencing depth threshold

ps_over30 <- prune_samples(
  sample_sums(ps) >= 30,
  ps
)
ps_over30
```

#### Agglomerating taxa

Microbiome datasets are often simplified by agglomerating taxa at higher taxonomic ranks (e.g. species, genus or family level). This reduces taxonomic resolution but can greatly simplify visualisation and interpretation.

```
# Example 4: agglomerate taxa at genus level
ps_genus <- tax_glom(
  ps,
  taxrank = "genus",
  NArm = TRUE
)

# After agglomeration, the taxa are grouped at the genus level, 
# but the taxa names still correspond to the original MAG IDs. 
# To make the object easier to interpret and visualise, 
# we can replace the taxa names with the corresponding genus names.

taxa_names(ps_genus) <- make.unique(
  as.character(tax_table(ps_genus)[, "genus"])
)
tax_table(ps_genus)
```

#### Transforming abundance values

Functions can also be applied directly to the abundance table. In this simple example, all abundance values are multiplied by two.

```
# Example 5: transform abundance values
ps_mod <- transform_sample_counts(
  ps,
  function(x) {x * 2}
)

# Compare total taxa abundances
taxa_sums(ps_mod)
taxa_sums(ps)
```


### 🔹 Step 4: Data visualisation with phyloseq

phyloseq includes several built-in visualisation functions that make it easy to quickly explore microbiome datasets. These functions are particularly useful for inspecting community structure, identifying dominant taxa, and exploring relationships between samples.

#### Visualising the phylogenetic tree

A simple tree plot can be useful to confirm that the phylogenetic tree has been correctly attached to the phyloseq object.

```
# A plain tree is sometimes useful just to check that the tree is attached.
plot_tree(ps)
```
In the resulting tree, we can see the MAGs at the tips of the tree, and each dot represents their abundance in each sample. This is the simplest possible way to visualise it, but there are ways to make the plot look nicer. This an example of what can be done from the phyloseq tutorial webpage:
![](https://joey711.github.io/phyloseq/plot_tree-examples_files/figure-html/unnamed-chunk-16-1.png)



#### Barplots of community composition

Barplots are one of the most common ways to visualise microbiome composition and are often easier to interpret than phylogenetic trees when first exploring a dataset.

In this example, taxa are coloured according to their phylum-level classification.

```
# Here we colour taxa by phylum.
plot_bar(ps, fill = "phylum")
```

#### Heatmaps

Heatmaps are useful for simultaneously visualising patterns across both samples and taxa. However, large microbiome datasets can quickly become visually crowded, so these plots are often easier to interpret after filtering or taxonomic agglomeration.

```
# plot_heatmap() is useful for showing patterns across samples and taxa.
plot_heatmap(ps_genus)
````

Here is a nice example of a heatmap 
![](https://joey711.github.io/phyloseq/plot_heatmap-examples_files/figure-html/unnamed-chunk-10-1.png)


### 🔹 Step 5: DIY

Now that you have explored some of the basic functionality of phyloseq, it is time to use it to explore your own dataset. Try to create a small set of exploratory analyses and visualisations to investigate what useful information can be extracted from the data.

Some suggested goals are:

1. Create barplots at different taxonomic levels (e.g. phylum, family, genus) to identify preliminary patterns across samples or body sites.

2. Visualise the phylogenetic tree together with abundance information to explore whether certain phylogenetic groups are associated with specific samples or environments.

3. Generate heatmaps to identify taxa showing similar patterns across samples belonging to the same body site or experimental group.

4. Explore how filtering low-abundance taxa or low-depth samples affects the visualisation and interpretation of the data.

5. Try agglomerating the dataset at different taxonomic ranks and compare how the resulting plots change.

Remember that exploratory analysis is an important step in microbiome studies. The goal is not only to generate figures, but also to begin thinking critically about which biological patterns may (or may not) be supported by the data.

💡 While using your favourite AI assistant might be tempting, all the information needed for this practical is already available in the phyloseq tutorials and documentation: https://joey711.github.io/phyloseq/index.html



## 🦠 2. Estimation and statistical testing of alpha diversity

In this session, we will continue working with the same phyloseq object created in the previous practical and use phyloseq’s built-in functions to explore patterns of **alpha diversity** across samples.

Alpha diversity describes the diversity observed **within individual samples**. Unlike beta diversity, which focuses on differences between samples, alpha diversity summarises how complex or diverse a single microbial community is.

In this practical, we will focus on two commonly used alpha-diversity metrics:

* **Observed richness** — the number of detected MAGs/taxa within a sample.
* **Shannon diversity** — a metric that accounts for both richness and the evenness of abundance distributions.

Throughout the session, we will move from simple exploratory visualisations to formal statistical testing.

### 🔹 Step 1: Alpha-diversity estimation

phyloseq provides convenient built-in functions to calculate and visualise alpha-diversity metrics directly from a phyloseq object.

The function `estimate_richness()` calculates alpha-diversity estimates for each sample, while `plot_richness()` provides quick visualisations of those estimates across samples or sample groups.

Both functions accept:

* a phyloseq object,
* and a vector specifying which diversity measures should be calculated.

In this session, we will focus on two of the most commonly used alpha-diversity metrics: Observed richness ("Observed") and Shannon diversity ("Shannon"). These metrics capture different aspects of diversity and are therefore not interchangeable.



#### Calculating alpha diversity

The function `estimate_richness()` calculates the selected diversity measures for every sample in the phyloseq object and returns the results as a data frame.

```
# Calculate Shannon diversity for all samples
shannon <- estimate_richness(
  ps,
  measures = c("Shannon")
)

head(shannon)
```

#### Visualising alpha diversity

The function `plot_richness()` creates quick exploratory visualisations of alpha-diversity patterns across samples.
The simplest possible plot displays diversity values for each sample individually.

```
# Basic alpha-diversity plot
plot_richness(
  ps,
  measures = c("Shannon")
)
```

In many cases, we are interested in comparing diversity across groups of samples. Metadata variables stored in the phyloseq object can be used directly for grouping and visualisation.

Here, samples are grouped according to the `body_site` metadata variable.

```
# Group samples by body site
plot_richness(
  ps,
  measures = c("Shannon"),
  x = "body_site"
)
```

Additional metadata variables can also be used to colour the points and facilitate interpretation.

```
# Colour samples according to another metadata variable
plot_richness(
  ps,
  measures = c("Shannon"),
  x = "body_site",
  color = "simulated"
)
```


#### 🧪 Exercise: Observed richness

Now let’s repeat the same exploration using **Observed richness** ("Observed") instead of Shannon diversity.

Take a few minutes to create and inspect equivalent plots for observed richness, and think about how the patterns compare with the Shannon diversity plots.

Questions to consider:

* Do the same sample groups show higher or lower diversity?
* Are the differences between groups stronger or weaker than for Shannon diversity?


### 🔹 Step 1: Statistical testing

The built-in plot_richness() function is very useful for quick exploratory visualisations, but in many analyses we also want to perform formal statistical testing to evaluate whether diversity differs significantly between groups of samples.

#### Combining alpha-diversity estimates with sample metadata

To do this, it is often convenient to extract the alpha-diversity values into a standard data frame and combine them with the sample metadata stored in the phyloseq object.

The code below calculates both Shannon diversity and Observed richness separately, converts the sample names into an explicit column (sample_id), extracts the sample metadata, and finally merges everything into a single table.


```
# Calculate Shannon diversity
shannon <- estimate_richness(
  ps,
  measures = "Shannon"
) %>%
  rownames_to_column("sample_id")

# Calculate observed richness
observed <- estimate_richness(
  ps_pa,
  measures = "Observed"
) %>%
  rownames_to_column("sample_id")

# Extract sample metadata
sample_df <- sample_data(ps) %>%
  data.frame() %>%
  rownames_to_column("sample_id")

# Combine diversity estimates and metadata
alpha_diversity <- inner_join(
  shannon,
  observed,
  by = "sample_id"
) %>%
  inner_join(
    sample_df,
    by = "sample_id"
  )
```


The resulting alpha_diversity data frame contains:

* one row per sample,
* alpha-diversity estimates,
* and all associated sample metadata variables.

This format is particularly useful because it allows us to use standard tidyverse and statistical functions for downstream analyses.

You can inspect the resulting table with:

```
head(alpha_diversity)
```

Now that all diversity estimates and metadata are combined into a single table, we can formally test whether alpha diversity differs between groups of samples.

A common first approach is to compare diversity across environments or sample types using statistical tests.

For example, we may want to ask:

_Do microbial communities from different body sites show significantly different alpha diversity?_

Before choosing a statistical test, it is important to remember that alpha-diversity values:

* are often not normally distributed,
* may contain unequal variances across groups,
* and can be strongly influenced by sequencing depth.

Because of this, non-parametric tests are frequently preferred in microbiome analyses.

In this practical, we will use the Kruskal–Wallis test, a non-parametric alternative to one-way ANOVA.

The Kruskal–Wallis test evaluates whether the distribution of diversity values differs across two or more groups.

#### Testing Shannon diversity across body sites

```
kuskal_shannon <- kruskal.test(
  shannon ~ body_site,
  data = alpha_diversity
)
kuskal_shannon
```

The output includes a p-value that helps us evaluate whether alpha-diversity distributions differ across the groups being compared. 

A small p-value (commonly < 0.05) suggests evidence against the null hypothesis that all groups have similar diversity distributions, whereas a larger p-value indicates that the observed differences could plausibly arise by chance.


#### Pairwise comparisons between groups

The Kruskal–Wallis test tells us whether there is evidence that diversity differs across groups overall, but it does not indicate which specific groups differ from each other.

To investigate this further, we can perform pairwise comparisons between all body-site groups using the Wilcoxon rank-sum test.

Because multiple comparisons are performed simultaneously, p-values should be adjusted to reduce the risk of false positives. Here, we use the Benjamini–Hochberg (BH) correction method.


```
pw_shannon <- pairwise.wilcox.test(
  x = alpha_diversity$Shannon,
  g = alpha_diversity$body_site,
  p.adjust.method = "BH"
)
pw_shannon
```

The output is a matrix containing adjusted p-values for every pairwise comparison between body sites.

Interpretation guidelines:

* Small adjusted p-values suggest evidence that the diversity distributions differ between two specific groups.
* Larger p-values indicate weaker evidence for differences between those groups.
* Because p-values are adjusted for multiple testing, the results are more conservative than unadjusted pairwise tests.

This type of analysis is commonly used after a significant Kruskal–Wallis test, but it can also be informative as an exploratory analysis even when the global test is not significant.



#### Visualising distributions with boxplots

Statistical tests are much easier to interpret when combined with visualisations.

A common approach is to display alpha-diversity distributions using boxplots together with individual sample points.

```
ggplot(alpha_diversity, aes(x = body_site, y = Shannon)) +
  geom_boxplot() +
  geom_jitter(width = 0.2) +
  theme_bw()
```




#### 🧪 Exercise: Testing observed richness

Repeat the same analysis using Observed richness instead of Shannon diversity.

Tasks:

1. Perform a Kruskal–Wallis test for Observed richness across body sites.
2. Create a boxplot visualisation similar to the one above.
3. Compare the results obtained for Shannon diversity and Observed richness.

Questions to consider:

* Do both metrics lead to the same biological interpretation?
* Which metric shows stronger differences between body sites?
* Why might richness and Shannon diversity behave differently?





#### Exercise: Effect of sequencing depth on alpha diversity

One important limitation of alpha-diversity estimation is that diversity metrics are often influenced by sequencing depth.

We can explore whether samples with more reads also tend to have higher diversity estimates.

```
# Total abundance per sample
sample_sums <- sample_sums(ps)

alpha_diversity$reads <- sample_sums[
  alpha_diversity$sample_id
]
# Plot relationship
ggplot(alpha_diversity, aes(x = reads, y = Shannon)) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_bw()
```

We can also test it statistically 

```
cor.test(
  alpha_diversity$reads,
  alpha_diversity$Shannon,
  method = "spearman"
)
```

Questions to consider:

* Do samples with more reads tend to show higher diversity?
* Is the relationship stronger for Observed richness or Shannon diversity?
* Why are richness metrics particularly sensitive to sequencing depth?