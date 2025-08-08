# Define the executable path (modify if needed)
$executablePath = "rvf_surveillance_forecast.exe"

# Define base path (modify if needed)
$basePath = ""

# Define the trajectory values
$trajectories = @(0)

# Define waiting time values
$waitingTimes = @(0, 3)

# Define transmission reduction scenario parameters.
$controlTrans = @(0.05, 0.1, 0.15)

# Define vaccination scenario parameters.
$controlVacs = @(0.1, 0.2, 0.3)

# Define movement scenario parameters.
$controlMoves = @(0.0, 0.5, 1.0)

# Loop through each trajectory and waiting time and construct the path
foreach ($trajectory in $trajectories) {

  # Format the trajectory with a leading zero.
  $formattedTrajectory = "{0:00}" -f $trajectory

  # Combine base path and waiting time into complete path
  $fullPath = $basePath + ("trajectory_$formattedTrajectory/")

  foreach ($waitingTime in $waitingTimes) {

    # Format waiting time with leading zero using string formatting
    $formattedWaitingTimePath = ""
    if ($waitingTime -ne 0) {
      $formattedWaitingTimePath = "waiting_time_" + ("{0:00}" -f $waitingTime) + "/"
    }

    # Combine base path and waiting time into complete path
    $fullPath = ("-io ") + $basePath + ("trajectory_$formattedTrajectory/") + $formattedWaitingTimePath

    # Add this to the argument list
    $argumentList = $fullPath

    foreach ($controlTran in $controlTrans) {

      # Format the control option.
      $formattedControlTran = "{0:d3}" -f [int32](100*$controlTran)

      # Define the folder to contain the control scenario.
      $controlPath = ("-o ") + ("control_trans_$formattedControlTran/")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlPath

      # Define the option for the control scenario argument.
      $controlTranArg = "-ct "
      for (($i = 0); $i -lt 3; $i++){
        $controlTranArg = $controlTranArg + ("$controlTran,")
      }
      $controlTranArg = $controlTranArg + ("$controlTran")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlTranArg

      # Start the process with the combined command
      Start-Process -FilePath $executablePath -ArgumentList $argumentList -NoNewWindow -Wait
    }

    # Reset the argument list
    $argumentList = $fullPath

    foreach ($controlVac in $controlVacs) {

      # Format the control option.
      $formattedControlVac = "{0:d3}" -f [int32](100*$controlVac)

      # Define the folder to contain the control scenario.
      $controlPath = ("-o ") + ("control_vac_$formattedControlVac/")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlPath

      # Define the option for the control scenario argument.
      $controlVacArg = "-cv "
      for (($i = 0); $i -lt 3; $i++){
        $controlVacArg = $controlVacArg + ("$controlVac,")
      }
      $controlVacArg = $controlVacArg + ("$controlVac")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlVacArg

      # Start the process with the combined command
      Start-Process -FilePath $executablePath -ArgumentList $argumentList -NoNewWindow -Wait
    }

    # Reset the argument list
    $argumentList = $fullPath

    foreach ($controlMove in $controlMoves) {

      # Format the control option.
      $formattedControlMove = "{0:d3}" -f [int32](100*$controlMove)

      # Define the folder to contain the control scenario.
      $controlPath = ("-o ") + ("control_move_$formattedControlMove/")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlPath

      # Define the option for the control scenario argument.
      $controlMoveArg = "-cm "
      for (($i = 0); $i -lt 3; $i++){
        $controlMoveArg = $controlMoveArg + ("$controlMove,")
      }
      $controlMoveArg = $controlMoveArg + ("$controlMove")

      # Add this to the argument list.
      $argumentList = $argumentList + (" ") + $controlMoveArg

      # Start the process with the combined command
      Start-Process -FilePath $executablePath -ArgumentList $argumentList -NoNewWindow -Wait
    }
  }
}