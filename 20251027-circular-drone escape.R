rm(list = ls())
set.seed(2024)
#========================================================================
#                 1. Set up a game universe (Encoding)
#========================================================================

draw_objects = function(J)
{  
	 r_o       =  runif(J,0.3,1)
   pi_vals   =  runif(J,-1,1)*pi
   o1        =  r_o*cos(pi_vals)     # x-coordinates of objects
   o2        =  r_o*sin(pi_vals)
	 return(cbind(o1,o2))
}
draw_starts = function(N = 1)
{
	r_x      =  runif(N,0,0.25)
	pi_x     =  runif(N,-1,1)*pi
	xt       =  matrix(cbind(r_x*cos(pi_x),r_x*sin(pi_x)),nrow = N,byrow = TRUE)
}

#set.seed(2024)
J       =  50  
objects = draw_objects(J)
xt      = draw_starts(N = 10)
delt    = 0.025             # How big are the steps you can take?
rad     = 0.05              # How close to an object before you crash?

# Just a function to plot the game:
plot_game = function(xt,objects,rad,cols = 1)
{
  plot(objects[,2]~objects[,1],type = 'n', ylim = c(-1,1), xlim = c(-1,1))
  symbols(objects[,1],objects[,2],circles = rep(rad,J),ylim = c(-1,1),xlim = c(-1,1),inches = FALSE,add = TRUE,bg = 'seagreen')
  points(xt[,2]~xt[,1], pch = 16, cex = 1,col = cols)
  pi_v = seq(-1,1,1/100)*pi
  y_edge = sin(pi_v)
  x_edge = cos(pi_v)
  lines(y_edge~x_edge)
  lines(c(0.25*y_edge)~c(0.25*x_edge),lty = 2)
}

plot_game(xt,objects,rad,'black')
#========================================================================
#                  2. Evaluating the game state
#========================================================================

game_status=function(xt,objects, rad)
{
  status    = 0
  min_dists = 0
  J         = dim(objects)[1]
  ones      = matrix(1, J, 1)
  
  for(i in 1:dim(xt)[1])
  {
    min_dists[i] =  min(sqrt(rowSums((objects-ones%*%xt[i,])^2)))
  }
  status = 1*(rowSums(xt^2)>= 1)-1*((min_dists<rad))
  
  ret = list(status = status,min_dists = min_dists) # You can return min dists
  return(ret)
}


game_status(xt, objects, rad)

# Just randomly move pieces for now:
control = function(xt,theta)
{
  N_games = dim(xt)[1]
  return(cbind(runif(N_games,-1,1),1))
}

play = function(x0, objects, rad, delt, theta, plt = FALSE, trace = FALSE)
{
  k            =  0   # Count how many steps
  xt           =  x0  # Set the initial coordinate(s) for the drone.
  trajectories = NULL
  
  # Check the game status:
  res_status  = game_status(x0, objects, rad)
  status      = res_status$status
  min_dist    = 1/(res_status$min_dists - rad)
  
  # Check which games are still active:
  terminal      = (res_status$status!=0)
  if(trace)
  {
     trajectories      = array(dim = c(dim(xt)[1], dim(xt)[2], 101))
  	 trajectories[,,1] = xt
  }
  if(plt)
  {
    plot_game(xt,objects,rad,'black')
  }
  
  
  
  
  while((any(status==0))&(k<100))
  {
    k = k + 1 
    
    # Now, let the model update the position of the pieces:
    
    ct = control(xt, min_dist, theta)
    xt = xt+ct*delt*cbind(1-terminal,1-terminal)

    # Checkk the game status after the positions are updates:
    res_status  = game_status(xt, objects, rad)
    status      = res_status$status
    min_dist    = 1/(res_status$min_dists - rad)
    terminal    = (res_status$status!=0)
    
    if(trace)
    {
      trajectories[,,k] = xt
    }
  }
  if(plt)
  {
    plot_game(xt,objects,rad,c('red','black','green')[status+2])
    title(main = paste0("Step/Iteration ", k))
  }
  
  return(list(k = k, status = status,xt= xt,trajectories = trajectories))
}


#========================================================================
#                  3. Control (Giving a Model Agency.)
#========================================================================

model = function(X,dist,theta,nodes)
{
   X = cbind(X, dist) 
  # Infer dimensions:
   N = dim(X)[1]
   p = dim(X)[2]
   q = 2
   dims = c(p,nodes,q)
  
   # Populate weight and bias matrices:
   index = 1:(dims[1]*dims[2])
   W1    = matrix(theta[index],dims[1],dims[2])
   index = max(index)+1:(dims[2]*dims[3])
   W2    = matrix(theta[index],dims[2],dims[3])
   index = max(index)+1:(dims[3]*dims[4])
   W3    = matrix(theta[index],dims[3],dims[4])

   index = max(index)+1:(dims[2])
   b1    = matrix(theta[index],dims[2],1)
   index = max(index)+1:(dims[3])
   b2    = matrix(theta[index],dims[3],1)
   index = max(index)+1:(dims[4])
   b3    = matrix(theta[index],dims[4],1)

   ones    = matrix(1, N, 1)
   a0      = t(X)
   
   # Evaluate the updating equation in matrix form
   a1 = tanh(t(W1)%*%a0+b1%*%t(ones))
   a2 = tanh(t(W2)%*%a1+b2%*%t(ones))
   a3 = tanh(t(W3)%*%a2+b3%*%t(ones))

   # Return a list of relevant objects:
   return(list(a3 = t(a3)))
}

p     = 3
q     = 2
nodes = 3
npars = p*nodes+nodes*nodes+nodes*q+nodes+nodes+q
npars
theta_rand = runif(npars,-1,1)



control = function(xt,dist,pars)
{
  res_model = model(xt[,,drop = FALSE],dist,pars,rep(nodes,2))
  return(res_model$a3)
 
}

res_play = play(xt, objects, rad, delt, theta_rand, plt  = TRUE, trace = TRUE)
lines(res_play$trajectories[,2,]~res_play$trajectories[,1,],col = 'grey')



#========================================================================
#                  4. Objectives and Fitness
#========================================================================

T_game = 1
play_a_game = function(theta)
{
  score = 0
  for(i in 1:T_game)
  {
    xt       = draw_starts(N = 1)
    objects  = draw_objects(J = 50)
    res_play = play(xt, objects, rad, delt, theta, plt  = TRUE, trace = TRUE)
    lines(res_play$trajectories[,2,]~res_play$trajectories[,1,],col = 'grey')
    
    score    = score + (res_play$status == +1) 
  }
  return(score)
}

play_a_game(theta_rand)



#========================================================================
#                  5. Evolutionary Learning
#========================================================================

library('GA')
obj = play_a_game
GA  = ga(type     = "real-valued", 
         fitness  = obj,
         lower    = rep(-10, npars),
         upper    = rep(10, npars),
         keepBest = TRUE, 
         maxiter  = 200,     # number of generations
         popSize  = 100      # population size
         )
         
plot(GA)


theta_hat = GA@solution[1,]
theta_hat

# i

xt_try = draw_starts(N = 100)
plot_game(xt_try,objects,rad,'black')
res_final = play(xt_try, objects, rad, delt, theta_hat, plt  = TRUE, trace = TRUE)
lines(res_final$trajectories[,2,]~res_final$trajectories[,1,],col = 'grey')
 
sum((res_final$status+1)/2)

# ii
xt_try = draw_starts(N = 100)
objects = draw_objects(J)

plot_game(xt_try,objects,rad,'black')
res_final = play(xt_try, objects, rad, delt, theta_hat, plt  = TRUE, trace = TRUE)
lines(res_final$trajectories[,2,]~res_final$trajectories[,1,],col = 'grey')

sum((res_final$status+1)/2)

 


