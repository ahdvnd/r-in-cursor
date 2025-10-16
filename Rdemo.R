# A simple ggplot2 demo in R

# Load ggplot2 library
library(ggplot2)

# Create a simple data frame
df <- data.frame(
  x = 1:10,
  y = c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
)

# Create a scatter plot with a line
p <- ggplot(df, aes(x = x, y = y)) +
  geom_point(color = "blue", size = 3) +
  geom_line(color = "red") +
  labs(
    title = "A Simple ggplot2 Demo",
    x = "X values",
    y = "Y values"
  ) +
  theme_minimal()

# Save the plot to PNG file (viewable in Cursor)
ggsave("plot1_ggplot_demo.png", plot = p, width = 8, height = 6, dpi = 300)
print("Plot 1 saved to plot1_ggplot_demo.png")



# Install MatchIt and cobalt if not already installed
if (!requireNamespace("MatchIt", quietly = TRUE)) {
  install.packages("MatchIt")
}
if (!requireNamespace("cobalt", quietly = TRUE)) {
  install.packages("cobalt")
}

# Load the libraries
library(MatchIt)
library(cobalt)

# Use the 'lalonde' data that comes with MatchIt
data("lalonde")

# Save lalonde to a dataframe called df
df2 <- lalonde

# Perform propensity score matching (nearest neighbor)
m.out <- matchit(treat ~ age + educ + race + married + nodegree + re74 + re75,
                 data = lalonde, method = "nearest")

# Show a summary of the matching
summary(m.out)

# Use cobalt's love.plot to show covariate balance before and after matching

p2 = love.plot(bal.tab(m.out), 
          var.order = "unadjusted", 
          threshold = .1, 
          abs = TRUE,
          stars = "raw", 
          var.names = c(
            "age" = "Age", "educ" = "Education", "race_black" = "Black",
            "race_hispan" = "Hispanic", "race_white" = "White",
            "married" = "Married", "nodegree" = "No Degree",
            "re74" = "Earnings 1974", "re75" = "Earnings 1975"
          ),
          title = "Covariate Balance: Before and After Matching",
          xlab = "hello"
)

print(p2)
# Save the plot to PNG file (viewable in Cursor)
ggsave("plot2_covariate_balance.png", plot = p2, width = 10, height = 8, dpi = 300)
print("Plot 2 saved to plot2_covariate_balance.png")


